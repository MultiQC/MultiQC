"""MultiQC submodule to parse QC JSON output from ccnv reference and ccnv ref-qc."""

import logging
from html import escape
from pathlib import Path
from typing import Any

from multiqc import BaseMultiqcModule
from multiqc.plots import bargraph, box, table
from multiqc.plots.table_object import ColumnDict
from multiqc.types import SectionAlert

from .common import (
    count_alert,
    drop_none,
    extract_run_version,
    int_col,
    iter_json_reports,
    parse_schema_version,
    pct_col,
    require_int,
)

log = logging.getLogger(__name__)

BRANCH_LABELS: dict[str, str] = {
    "autosomal": "Autosomal",
    "female_sex": "Female Sex",
    "male_sex": "Male Sex",
}

BIN_STATUS_CATEGORIES: dict[str, dict[str, str]] = {
    "valid": {"name": "Valid", "color": "#4daf4a"},
    "masked": {"name": "Masked", "color": "#999999"},
    "invalid_unmasked": {"name": "Unmasked (Invalid)", "color": "#e41a1c"},
}

COHORT_SEX_CATEGORIES: dict[str, dict[str, str]] = {
    "female": {"name": "Female", "color": "#e7298a"},
    "male": {"name": "Male", "color": "#377eb8"},
    "other": {"name": "Other", "color": "#999999"},
}

SCREENING_REASON_CATEGORIES: dict[str, dict[str, str]] = {
    "low_depth": {"name": "Low Depth", "color": "#d73027"},
    "empty_autosome": {"name": "Empty Autosome", "color": "#f46d43"},
    "autosomal_imbalance": {"name": "Autosomal Imbalance", "color": "#fdae61"},
    "sex_anomaly": {"name": "Sex Anomaly", "color": "#8073ac"},
    "high_dispersion": {"name": "High Dispersion", "color": "#4575b4"},
}


def _parse_cohort_screening(raw_screening: Any, filename: str) -> dict[str, Any] | None:
    if raw_screening is None:
        return None
    if not isinstance(raw_screening, dict):
        raise TypeError(f"Invalid 'screening' object in ccnv reference QC report {filename}")
    try:
        action = raw_screening["action"]
        input_sample_count = require_int(
            raw_screening["input_sample_count"], "screening.input_sample_count", "reference", filename
        )
        retained_sample_count = require_int(
            raw_screening["retained_sample_count"], "screening.retained_sample_count", "reference", filename
        )
        flagged_count = require_int(raw_screening["flagged_count"], "screening.flagged_count", "reference", filename)
        excluded_count = require_int(raw_screening["excluded_count"], "screening.excluded_count", "reference", filename)
        raw_reason_counts = raw_screening["reason_counts"]
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err

    if not isinstance(action, str):
        raise TypeError(f"Invalid 'screening.action' in ccnv reference QC report {filename}")
    if not isinstance(raw_reason_counts, dict):
        raise TypeError(f"Invalid 'screening.reason_counts' object in ccnv reference QC report {filename}")

    reason_counts: dict[str, int] = {}
    for reason, count in raw_reason_counts.items():
        if not isinstance(reason, str):
            raise TypeError(f"Invalid 'screening.reason_counts' key in ccnv reference QC report {filename}")
        reason_counts[reason] = require_int(count, f"screening.reason_counts.{reason}", "reference", filename)

    flagged_pct = (100.0 * flagged_count / input_sample_count) if input_sample_count > 0 else None
    excluded_pct = (100.0 * excluded_count / input_sample_count) if input_sample_count > 0 else None
    reasons_summary = (
        ", ".join(f"{reason}={count}" for reason, count in sorted(reason_counts.items())) if reason_counts else None
    )

    return {
        "action": action,
        "input_sample_count": input_sample_count,
        "retained_sample_count": retained_sample_count,
        "flagged_count": flagged_count,
        "excluded_count": excluded_count,
        "flagged_pct": flagged_pct,
        "excluded_pct": excluded_pct,
        "reason_counts": reason_counts,
        "reasons_summary": reasons_summary,
    }


def _branch_label(branch_name: str) -> str:
    return BRANCH_LABELS.get(branch_name, branch_name.replace("_", " ").title())


def parse_reference_report(raw: dict[str, Any], filename: str) -> dict[str, Any]:
    """Parse a decoded ccnv reference / ref-qc QC JSON dict into structured metrics."""
    schema_version = parse_schema_version(raw, "reference", filename)
    try:
        overall_verdict = raw["overall_verdict"]
        worst_severity = raw["worst_severity"]
        messages = list(raw["messages"])
        parameters = raw["parameters"]
        cohort = raw["cohort"]
        branches_raw = raw["branches"]
        if not isinstance(overall_verdict, str):
            raise TypeError(f"Invalid 'overall_verdict' in ccnv reference QC report {filename}")
        if not isinstance(parameters, dict):
            raise TypeError(f"Invalid 'parameters' object in ccnv reference QC report {filename}")
        if not isinstance(cohort, dict):
            raise TypeError(f"Invalid 'cohort' object in ccnv reference QC report {filename}")
        if not isinstance(branches_raw, dict):
            raise TypeError(f"Invalid 'branches' object in ccnv reference QC report {filename}")

        bin_size = parameters["bin_size"]
        mode = parameters["mode"]
        prenatal_bin_size = parameters["prenatal_bin_size"]
        pca_components = parameters["pca_components"]
        min_ref_bins = parameters["min_ref_bins"]
        is_flat = bool(parameters["flat"])
        autosomal_contigs = parameters["autosomal_contigs"]
        sex_contigs = parameters["sex_contigs"]
        sex_signal_contig = parameters["sex_signal_contig"]
        sex_cutoff = parameters["sex_cutoff"]
        sex_source = parameters["sex_source"]
        gc_corrected = bool(parameters["gc_corrected"])
        mappability_corrected = bool(parameters["mappability_corrected"])
        fragmentomics_corrected = bool(parameters["fragmentomics_corrected"])
        min_mappability = parameters["min_mappability"]

        sample_count = cohort["sample_count"]
        sample_sexes = cohort["sample_sexes"]
        sex_inference = cohort["sex_inference"]
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err

    n_female: int | None = None
    n_male: int | None = None
    n_other_sex: int | None = None
    if sample_sexes is not None:
        n_female = 0
        n_male = 0
        n_other_sex = 0
        for label in sample_sexes:
            norm = str(label).strip().lower()
            if norm == "female":
                n_female += 1
            elif norm == "male":
                n_male += 1
            else:
                n_other_sex += 1

    sex_fractions: list[float] = []
    sex_inference_cutoff: float | None = None
    sex_inference_passed: bool | None = None
    sex_inference_reason: str | None = None
    n_quarantined: int | None = None
    if sex_inference is not None:
        if not isinstance(sex_inference, dict):
            raise TypeError(f"Invalid 'sex_inference' object in ccnv reference QC report {filename}")
        try:
            sex_inference_cutoff = sex_inference["cutoff"]
            raw_fractions = sex_inference["fractions"]
            sex_inference_passed = bool(sex_inference["passed"])
        except KeyError as err:
            raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err
        for val in raw_fractions:
            if val is None:
                continue
            if isinstance(val, bool) or not isinstance(val, (int, float)):
                raise TypeError(f"Invalid sex_inference fraction {val!r} in ccnv reference QC report {filename}")
            sex_fractions.append(float(val))
        quarantined = sex_inference.get("quarantined_indices")
        n_quarantined = len(quarantined) if isinstance(quarantined, list) else None
        raw_reason = sex_inference.get("reason")
        sex_inference_reason = str(raw_reason) if raw_reason is not None else None

    screening = _parse_cohort_screening(cohort.get("screening"), filename)

    branches: dict[str, dict[str, Any]] = {}
    for branch_name, b_raw in branches_raw.items():
        if not isinstance(b_raw, dict):
            raise TypeError(f"Invalid branch '{branch_name}' in ccnv reference QC report {filename}")
        try:
            n_bins = b_raw["n_bins"]
            n_valid = b_raw["n_valid"]
            n_masked = b_raw["n_masked"]
            mask_pct = b_raw["mask_pct"]
            verdict = b_raw["verdict"]
            message = b_raw["message"]

            if n_valid > 0:
                mean_of_means = b_raw["mean_of_means"]
                std_of_means = b_raw["std_of_means"]
                n_mean_outlier = b_raw["n_mean_outlier"]
                outlier_pct = b_raw["outlier_pct"]
                n_low_refs = b_raw["n_low_refs"]
                sig_raw = b_raw["signal_contig_metrics"]
            else:
                mean_of_means = b_raw.get("mean_of_means")
                std_of_means = b_raw.get("std_of_means")
                n_mean_outlier = b_raw.get("n_mean_outlier")
                outlier_pct = b_raw.get("outlier_pct")
                n_low_refs = b_raw.get("n_low_refs")
                sig_raw = b_raw.get("signal_contig_metrics")
        except KeyError as err:
            raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err

        signal_contig: str | None = None
        signal_unmasked_pct: float | None = None
        signal_usable_pct: float | None = None
        signal_n_bins: int | None = None
        signal_n_valid: int | None = None
        signal_n_usable: int | None = None
        if sig_raw is not None:
            if not isinstance(sig_raw, dict):
                raise TypeError(f"Invalid 'signal_contig_metrics' in ccnv reference QC report {filename}")
            try:
                signal_contig = sig_raw["signal_contig"]
                signal_n_bins = sig_raw["n_bins"]
                signal_n_valid = sig_raw["n_valid"]
                signal_n_usable = sig_raw["n_usable"]
                signal_usable_pct = sig_raw["usable_pct"]
            except KeyError as err:
                raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err
            signal_unmasked_pct = sig_raw.get("unmasked_pct")

        branches[str(branch_name)] = {
            "verdict": verdict,
            "n_bins": n_bins,
            "n_valid": n_valid,
            "n_masked": n_masked,
            "invalid_unmasked": max(0, n_bins - n_valid - n_masked),
            "mask_pct": mask_pct,
            "mean_of_means": mean_of_means,
            "std_of_means": std_of_means,
            "n_mean_outlier": n_mean_outlier,
            "outlier_pct": outlier_pct,
            "n_low_refs": n_low_refs,
            "signal_contig": signal_contig,
            "signal_n_bins": signal_n_bins,
            "signal_n_valid": signal_n_valid,
            "signal_n_usable": signal_n_usable,
            "signal_unmasked_pct": signal_unmasked_pct,
            "signal_usable_pct": signal_usable_pct,
            "message": message or None,
        }

    prenatal: dict[str, Any] | None = None
    raw_prenatal = raw.get("prenatal")
    if raw_prenatal is not None:
        if not isinstance(raw_prenatal, dict):
            raise TypeError(f"Invalid 'prenatal' object in ccnv reference QC report {filename}")
        try:
            prenatal = {
                "usable_autosomal_bins": raw_prenatal["usable_autosomal_bins"],
                "informative_ffy_bins": raw_prenatal["informative_ffy_bins"],
                "yfrac_threshold": raw_prenatal["yfrac_threshold"],
                "female_chrx_ratio_std": raw_prenatal["female_chrx_ratio_std"],
            }
        except KeyError as err:
            raise KeyError(f"Missing required field {err} in ccnv reference QC report {filename}") from err

    overview: dict[str, Any] = {
        "schema_version": schema_version,
        "overall_verdict": overall_verdict,
        "worst_severity": worst_severity,
        "mode": mode,
        "flat": "Yes" if is_flat else "No",
        "bin_size": bin_size,
        "prenatal_bin_size": prenatal_bin_size,
        "sample_count": sample_count,
        "n_female": n_female,
        "n_male": n_male,
        "n_other_sex": n_other_sex,
        "sex_source": sex_source,
        "sex_signal_contig": sex_signal_contig,
        "sex_cutoff": sex_cutoff,
        "n_quarantined": n_quarantined,
        "pca_components": pca_components,
        "min_ref_bins": min_ref_bins,
        "n_autosomal_contigs": len(autosomal_contigs),
        "n_sex_contigs": len(sex_contigs),
        "gc_corrected": "Yes" if gc_corrected else "No",
        "mappability_corrected": "Yes" if mappability_corrected else "No",
        "fragmentomics_corrected": "Yes" if fragmentomics_corrected else "No",
        "min_mappability": min_mappability,
        "messages": "; ".join(messages) if messages else None,
    }
    if screening is not None:
        overview.update(
            {
                "screening_action": screening["action"],
                "screening_input_samples": screening["input_sample_count"],
                "screening_flagged": screening["flagged_count"],
                "screening_excluded": screening["excluded_count"],
                "screening_excluded_pct": screening["excluded_pct"],
            }
        )
    if prenatal is not None:
        overview.update(
            {
                "prenatal_usable_autosomal_bins": prenatal["usable_autosomal_bins"],
                "prenatal_informative_ffy_bins": prenatal["informative_ffy_bins"],
                "prenatal_yfrac_threshold": prenatal["yfrac_threshold"],
                "prenatal_female_chrx_ratio_std": prenatal["female_chrx_ratio_std"],
            }
        )

    return {
        "reference_path": raw.get("reference_path"),
        "version": extract_run_version(raw),
        "overall_verdict": overall_verdict,
        "overview": overview,
        "branches": branches,
        "has_sample_sexes": sample_sexes is not None,
        "sex_fractions": sex_fractions,
        "sex_inference_cutoff": sex_inference_cutoff,
        "sex_inference_passed": sex_inference_passed,
        "sex_inference_reason": sex_inference_reason,
        "screening": screening,
        "prenatal": prenatal,
    }


def parse_ccnv_reference(module: BaseMultiqcModule) -> int:
    """Find ccnv reference / ref-qc QC JSON files, add sections, and export TSV data."""
    records: dict[str, dict[str, Any]] = {}

    for f, raw in iter_json_reports(module, "ccnv/reference"):
        parsed = parse_reference_report(raw, f["fn"])

        ref_path = parsed["reference_path"]
        ref_name = (
            module.clean_s_name(Path(ref_path).name, f) if isinstance(ref_path, str) and ref_path else f["s_name"]
        )

        if ref_name in records:
            log.debug(f"Duplicate reference name found! Overwriting: {ref_name}")

        module.add_data_source(f, s_name=ref_name, section="reference")
        module.add_software_version(parsed["version"], ref_name)
        records[ref_name] = parsed

    records = module.ignore_samples(records)
    if not records:
        return 0

    _add_overview_section(module, records)
    branch_export = _add_branch_sections(module, records)
    _add_cohort_sex_section(module, records)
    _add_sex_inference_section(module, records)
    _add_cohort_screening_section(module, records)
    _add_prenatal_section(module, records)

    overview_export = {ref_name: drop_none(rec["overview"]) for ref_name, rec in records.items()}
    module.write_data_file(overview_export, "multiqc_ccnv_reference")
    if branch_export:
        module.write_data_file({k: drop_none(v) for k, v in branch_export.items()}, "multiqc_ccnv_reference_branches")

    return len(records)


def _add_overview_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "overall_verdict": {
            "title": "Verdict",
            "description": "Overall reference usability verdict (PASS, WARN, or FAIL)",
            "scale": False,
        },
        "mode": {"title": "Mode", "description": "Reference model mode (germline or prenatal)", "scale": False},
        "flat": {
            "title": "Flat",
            "description": "Whether reference was built from a flat FASTA without a control cohort",
            "scale": False,
        },
        "bin_size": int_col("Bin Size", "Genomic bin size in base pairs", "Blues", suffix=" bp"),
        "prenatal_bin_size": int_col(
            "Prenatal Bin Size", "Coarsened bin size for prenatal FFA/FFX models", "Purples", suffix=" bp", hidden=True
        ),
        "sample_count": int_col("Cohort Samples", "Number of control samples in reference cohort", "Blues"),
        "n_female": int_col("Female", "Number of female samples in reference cohort", "RdPu"),
        "n_male": int_col("Male", "Number of male samples in reference cohort", "Blues"),
        "sex_source": {"title": "Sex Source", "description": "Source of cohort sex labels", "scale": False},
        "n_quarantined": int_col("Quarantined", "Cohort samples quarantined as sex-inference outliers", "OrRd"),
        "screening_action": {
            "title": "Screening Action",
            "description": "Pre-reference cohort anomaly screening action (exclude, warn, or fail)",
            "scale": False,
            "hidden": True,
        },
        "screening_flagged": int_col(
            "Screened Flagged",
            "Cohort samples flagged during pre-reference anomaly screening",
            "YlOrRd",
            hidden=True,
        ),
        "screening_excluded": int_col(
            "Screened Excluded",
            "Cohort samples excluded during pre-reference anomaly screening",
            "OrRd",
            hidden=True,
        ),
        "pca_components": int_col(
            "PCA Components", "Number of PCA components retained in the reference model", "Greens"
        ),
        "min_ref_bins": int_col(
            "Min Ref Bins", "Minimum within-sample prototype reference bins required", "Greys", hidden=True
        ),
        "n_autosomal_contigs": int_col(
            "Autosomal Contigs", "Count of autosomal contigs in reference", "Greens", hidden=True
        ),
        "n_sex_contigs": int_col("Sex Contigs", "Count of sex contigs in reference", "Purples", hidden=True),
        "gc_corrected": {
            "title": "GC Corrected",
            "description": "Whether GC covariate correction was enabled",
            "scale": False,
            "hidden": True,
        },
        "mappability_corrected": {
            "title": "Mappability Corrected",
            "description": "Whether mappability covariate correction was enabled",
            "scale": False,
            "hidden": True,
        },
        "fragmentomics_corrected": {
            "title": "Fragmentomics Corrected",
            "description": "Whether fragmentomics covariate correction was enabled",
            "scale": False,
            "hidden": True,
        },
        "min_mappability": {
            "title": "Min Mappability",
            "description": "Minimum mappability threshold for unmasked bins",
            "min": 0,
            "max": 1,
            "format": "{:.2f}",
            "scale": "Blues",
            "hidden": True,
        },
        "messages": {"title": "Messages", "description": "Reference QC diagnostic messages", "scale": False},
    }

    alerts: list[SectionAlert] = []
    failed = sorted(ref_name for ref_name, rec in records.items() if rec["overall_verdict"] == "FAIL")
    if failed:
        alerts.append(
            count_alert(
                failed,
                "failed reference usability QC (`FAIL`; see Messages column).",
                noun="reference",
                level="danger",
            )
        )
    warned = sorted(ref_name for ref_name, rec in records.items() if rec["overall_verdict"] == "WARN")
    if warned:
        alerts.append(
            count_alert(
                warned,
                "completed reference QC with warnings (`WARN`; see Messages column).",
                noun="reference",
                level="warning",
            )
        )

    table_data = {ref_name: drop_none(rec["overview"]) for ref_name, rec in records.items()}
    module.add_section(
        name="Reference Overview",
        anchor="ccnv-reference-overview",
        description="Reference model usability verdicts, cohort composition, and build parameters from <code>ccnv reference</code> / <code>ccnv ref-qc</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={
                "id": "ccnv-reference-overview-table",
                "title": "ccnv: Reference Overview",
                "namespace": "ccnv",
                "col1_header": "Reference",
            },
        ),
        alerts=alerts or None,
    )


def _add_branch_sections(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    branch_rows: dict[str, dict[str, Any]] = {}
    for ref_name, rec in records.items():
        for branch_name, branch_data in rec["branches"].items():
            row_key = f"{ref_name} ({_branch_label(branch_name)})"
            branch_rows[row_key] = branch_data

    if not branch_rows:
        return {}

    headers: dict[str, ColumnDict] = {
        "verdict": {"title": "Verdict", "description": "Branch usability verdict", "scale": False},
        "n_bins": int_col("Total Bins", "Total bins in branch", "Blues"),
        "n_valid": int_col("Valid Bins", "Unmasked bins with finite prototype distances", "Greens"),
        "n_masked": int_col("Masked Bins", "Masked bins excluded from branch", "OrRd"),
        "mask_pct": pct_col("Masked %", "Percentage of branch bins masked", "OrRd"),
        "mean_of_means": {
            "title": "Mean Dist",
            "description": "Mean of per-bin mean prototype distances",
            "min": 0,
            "format": "{:.3f}",
            "scale": "YlOrRd",
        },
        "std_of_means": {
            "title": "Std Dist",
            "description": "Standard deviation of per-bin mean prototype distances",
            "min": 0,
            "format": "{:.3f}",
            "scale": "YlOrRd",
        },
        "n_mean_outlier": int_col("Outlier Bins", "Bins exceeding 3 sigma above mean prototype distance", "OrRd"),
        "outlier_pct": pct_col("Outlier %", "Percentage of valid bins flagged as distance outliers", "OrRd"),
        "n_low_refs": int_col("Low-Ref Bins", "Bins with fewer than min_ref_bins prototype neighbors", "YlOrRd"),
        "signal_contig": {
            "title": "Signal Contig",
            "description": "Sex-signal contig evaluated in male branch (e.g. chrY)",
            "scale": False,
        },
        "signal_unmasked_pct": pct_col("Signal Unmasked %", "Percentage of signal contig bins unmasked", "RdYlGn"),
        "signal_usable_pct": pct_col(
            "Signal Usable %", "Percentage of signal contig bins usable with sufficient prototypes", "RdYlGn"
        ),
        "message": {"title": "Message", "description": "Branch QC diagnostic message", "scale": False},
    }

    table_data = {row_key: drop_none(row) for row_key, row in branch_rows.items()}
    module.add_section(
        name="Reference Branch QC",
        anchor="ccnv-reference-branches",
        description="Per-branch bin masking, prototype distance dispersion, and sex-signal contig usability.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={
                "id": "ccnv-reference-branches-table",
                "title": "ccnv: Reference Branch QC",
                "namespace": "ccnv",
                "col1_header": "Reference Branch",
            },
        ),
    )

    bin_plot_data = {
        row_key: {
            "valid": row["n_valid"],
            "masked": row["n_masked"],
            "invalid_unmasked": row["invalid_unmasked"],
        }
        for row_key, row in branch_rows.items()
        if row["n_bins"] > 0
    }
    empty_branches = sorted(set(branch_rows) - set(bin_plot_data))
    bin_alert = (
        count_alert(
            empty_branches,
            "had zero bins and is hidden from this plot.",
            "had zero bins and are hidden from this plot.",
            noun="branch",
            plural_noun="branches",
        )
        if empty_branches
        else None
    )

    module.add_section(
        name="Reference Branch Bin Status",
        anchor="ccnv-reference-branch-bins",
        description="Distribution of valid, masked, and invalid unmasked bins per reference branch.",
        plot=(
            bargraph.plot(
                bin_plot_data,
                BIN_STATUS_CATEGORIES,
                pconfig={
                    "id": "ccnv-reference-branch-bins-plot",
                    "title": "ccnv: Reference Branch Bin Status",
                    "ylab": "Bins",
                    "cpswitch": True,
                },
            )
            if bin_plot_data
            else None
        ),
        alerts=bin_alert,
    )

    return branch_rows


def _add_cohort_sex_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    sex_records = {ref_name: rec for ref_name, rec in records.items() if rec["has_sample_sexes"]}
    if not sex_records:
        return

    plot_data = {
        ref_name: {
            "female": rec["overview"]["n_female"] or 0,
            "male": rec["overview"]["n_male"] or 0,
            "other": rec["overview"]["n_other_sex"] or 0,
        }
        for ref_name, rec in sex_records.items()
        if (rec["overview"]["n_female"] or 0) + (rec["overview"]["n_male"] or 0) + (rec["overview"]["n_other_sex"] or 0)
        > 0
    }
    missing = sorted(set(records) - set(plot_data))
    alert = (
        count_alert(
            missing,
            "did not report cohort sample sex counts (for example, flat FASTA references).",
            noun="reference",
        )
        if missing
        else None
    )

    module.add_section(
        name="Reference Cohort Sex Composition",
        anchor="ccnv-reference-cohort-sex",
        description="Sex breakdown of control samples included in each reference cohort.",
        plot=(
            bargraph.plot(
                plot_data,
                COHORT_SEX_CATEGORIES,
                pconfig={
                    "id": "ccnv-reference-cohort-sex-plot",
                    "title": "ccnv: Reference Cohort Sex Composition",
                    "ylab": "Samples",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )


def _add_sex_inference_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    fractions_by_ref = {ref_name: rec["sex_fractions"] for ref_name, rec in records.items() if rec["sex_fractions"]}
    if not fractions_by_ref:
        return

    summary_parts: list[str] = []
    for ref_name in fractions_by_ref:
        rec = records[ref_name]
        cutoff = rec["sex_inference_cutoff"]
        cutoff_str = f"{cutoff:.6g}" if isinstance(cutoff, (int, float)) else "none"
        status = "passed" if rec["sex_inference_passed"] else "failed"
        reason = rec["sex_inference_reason"]
        reason_part = f", {escape(reason)}" if reason else ""
        summary_parts.append(f"<code>{escape(ref_name)}</code>: cutoff={cutoff_str} ({status}{reason_part})")

    module.add_section(
        name="Reference Sex-Inference Signal Fractions",
        anchor="ccnv-reference-sex-inference",
        description=(
            "<p>Distribution of cohort sex-signal contig read fractions used to separate male and female control samples. "
            + "; ".join(summary_parts)
            + ".</p>"
        ),
        plot=box.plot(
            list_of_data_by_sample=fractions_by_ref,
            pconfig={
                "id": "ccnv-reference-sex-inference-plot",
                "title": "ccnv: Reference Sex-Inference Signal Fractions",
                "xlab": "Signal Contig Read Fraction",
                "boxpoints": "all",
            },
        ),
    )


def _add_cohort_screening_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    screened = {ref_name: rec["screening"] for ref_name, rec in records.items() if rec["screening"] is not None}
    if not screened:
        return

    headers: dict[str, ColumnDict] = {
        "action": {
            "title": "Action",
            "description": "Pre-reference cohort anomaly screening policy (exclude, warn, or fail)",
            "scale": False,
        },
        "input_sample_count": int_col("Input Samples", "Total control samples submitted for screening", "Blues"),
        "retained_sample_count": int_col(
            "Retained Samples", "Control samples retained for reference fitting after screening", "Greens"
        ),
        "flagged_count": int_col("Flagged", "Control samples flagged by one or more anomaly checks", "YlOrRd"),
        "flagged_pct": pct_col("Flagged %", "Percentage of input control samples flagged", "YlOrRd"),
        "excluded_count": int_col("Excluded", "Control samples excluded from reference fitting", "OrRd"),
        "excluded_pct": pct_col("Excluded %", "Percentage of input control samples excluded", "OrRd"),
        "reasons_summary": {
            "title": "Reason Counts",
            "description": "Counts of flagged control samples by screening anomaly category",
            "scale": False,
        },
    }

    alerts: list[SectionAlert] = []
    warn_retained = sorted(
        ref_name for ref_name, data in screened.items() if data["action"] == "warn" and data["flagged_count"] > 0
    )
    if warn_retained:
        alerts.append(
            count_alert(
                warn_retained,
                "flagged anomalous control samples that were retained under `warn` action.",
                noun="reference",
                level="warning",
            )
        )
    excluded_refs = sorted(ref_name for ref_name, data in screened.items() if data["excluded_count"] > 0)
    if excluded_refs:
        alerts.append(
            count_alert(
                excluded_refs,
                "excluded anomalous control samples during pre-reference screening.",
                noun="reference",
                level="info",
            )
        )

    table_data = {
        ref_name: drop_none({k: v for k, v in data.items() if k != "reason_counts"})
        for ref_name, data in screened.items()
    }
    module.add_section(
        name="Reference Cohort Screening",
        anchor="ccnv-reference-screening",
        description="Pre-reference cohort anomaly screening verdicts and sample retention counts.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={
                "id": "ccnv-reference-screening-table",
                "title": "ccnv: Reference Cohort Screening",
                "namespace": "ccnv",
                "col1_header": "Reference",
            },
        ),
        alerts=alerts or None,
    )

    reason_plot_data = {
        ref_name: positive_reasons
        for ref_name, data in screened.items()
        if (positive_reasons := {r: c for r, c in data["reason_counts"].items() if c > 0})
    }
    if not reason_plot_data:
        return

    cats: dict[str, dict[str, str]] = {
        reason: SCREENING_REASON_CATEGORIES[reason]
        for reason in SCREENING_REASON_CATEGORIES
        if any(reason in row for row in reason_plot_data.values())
    }
    for row in reason_plot_data.values():
        for reason in row:
            if reason not in cats:
                cats[reason] = {"name": reason.replace("_", " ").title()}

    clean_refs = sorted(set(screened) - set(reason_plot_data))
    reason_alert = (
        count_alert(
            clean_refs,
            "had zero flagged samples and is hidden from this plot.",
            "had zero flagged samples and are hidden from this plot.",
            noun="reference",
        )
        if clean_refs
        else None
    )

    module.add_section(
        name="Reference Cohort Screening Reasons",
        anchor="ccnv-reference-screening-reasons",
        description="Breakdown of pre-reference screening anomaly flags per reference cohort (a sample may trigger multiple checks).",
        plot=bargraph.plot(
            reason_plot_data,
            cats,
            pconfig={
                "id": "ccnv-reference-screening-reasons-plot",
                "title": "ccnv: Reference Cohort Screening Reasons",
                "ylab": "Flagged Checks",
                "cpswitch": True,
            },
        ),
        alerts=reason_alert,
    )


def _add_prenatal_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    prenatal_data = {ref_name: rec["prenatal"] for ref_name, rec in records.items() if rec["prenatal"] is not None}
    if not prenatal_data:
        return

    headers: dict[str, ColumnDict] = {
        "usable_autosomal_bins": int_col(
            "Usable Autosomal Bins", "Unmasked autosomal bins in prenatal reference model", "Blues"
        ),
        "informative_ffy_bins": int_col(
            "Informative FFY Bins", "Informative chrY MSY bins for prenatal FFY estimation", "Purples"
        ),
        "yfrac_threshold": {
            "title": "Y-Fraction Threshold",
            "description": "chrY fraction threshold separating male and female fetal calls",
            "min": 0,
            "format": "{:.6f}",
            "scale": "Greens",
        },
        "female_chrx_ratio_std": {
            "title": "Female ChrX Ratio Std",
            "description": "Standard deviation of chrX ratio across female-fetus controls",
            "min": 0,
            "format": "{:.6f}",
            "scale": "YlOrRd",
        },
    }

    module.add_section(
        name="Prenatal Reference Metrics",
        anchor="ccnv-reference-prenatal",
        description="Prenatal reference model bin support and calibration thresholds from <code>ccnv reference --mode prenatal</code>.",
        plot=table.plot(
            prenatal_data,
            headers,
            pconfig={
                "id": "ccnv-reference-prenatal-table",
                "title": "ccnv: Prenatal Reference Metrics",
                "namespace": "ccnv",
                "col1_header": "Reference",
            },
        ),
    )
