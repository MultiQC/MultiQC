"""MultiQC submodule to parse QC JSON output from ccnv predict."""

import json
import logging
from typing import Any

from multiqc import BaseMultiqcModule, config
from multiqc.plots import bargraph, table
from multiqc.plots.table_object import ColumnDict, ValueT
from multiqc.types import SectionAlert

log = logging.getLogger(__name__)

FILTER_DROP_CATEGORIES: dict[str, dict[str, str]] = {
    "unmapped": {"name": "Unmapped", "color": "#d73027"},
    "mapq": {"name": "Low MAPQ", "color": "#f46d43"},
    "duplicate": {"name": "Duplicate", "color": "#fdae61"},
    "secondary": {"name": "Secondary", "color": "#74add1"},
    "supplementary": {"name": "Supplementary", "color": "#4575b4"},
    "improper_pair": {"name": "Improper Pair", "color": "#8073ac"},
    "no_start": {"name": "No Start", "color": "#999999"},
}

CNV_CALL_CATEGORIES: dict[str, dict[str, str]] = {
    "gain_calls": {"name": "Gains", "color": "#377eb8"},
    "loss_calls": {"name": "Losses", "color": "#e41a1c"},
}

FRAGMENTOMICS_WARNING_LABELS: dict[str, str] = {
    "WARN_HIGH_LEUKOCYTE_DNA": "High leukocyte DNA (>5% HMW)",
}

FF_ESTIMATOR_CATEGORIES: dict[str, dict[str, str]] = {
    "active_ff": {"name": "Active FF", "color": "#1b9e77"},
    "effective_ff": {"name": "Effective FF", "color": "#d95f02"},
    "ffy": {"name": "FFY (chrY)", "color": "#7570b3"},
    "ffx": {"name": "FFX (chrX)", "color": "#e7298a"},
    "ffa": {"name": "FFA (Autosomal)", "color": "#66a61e"},
    "ff_size": {"name": "FF Size (Fragmentomics)", "color": "#e6ab02"},
}

ORIGIN_LABELS: dict[str, str] = {
    "FETAL_CONSTITUTIONAL": "Fetal Constitutional",
    "MATERNAL_MOSAIC": "Maternal Mosaic",
    "MATERNAL_AND_FETAL_INHERITED": "Maternal & Fetal Inherited",
    "PLACENTAL_MOSAIC": "Placental Mosaic",
    "INDETERMINATE": "Indeterminate",
}


def _to_pct(val: ValueT) -> ValueT:
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return float(val) * 100.0
    return val


def _drop_none(mapping: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in mapping.items() if v is not None}


def _proportion_pct_col(
    title: str,
    description: str,
    scale: str,
    *,
    fmt: str = "{:.2f}",
    max_val: float | None = 100,
    min_val: float | None = 0,
    hidden: bool = False,
) -> ColumnDict:
    col: ColumnDict = {
        "title": title,
        "description": description,
        "suffix": "%",
        "format": fmt,
        "scale": scale,
        "modify": _to_pct,
    }
    if min_val is not None:
        col["min"] = min_val
    if max_val is not None:
        col["max"] = max_val
    if hidden:
        col["hidden"] = True
    return col


def _int_col(title: str, description: str, scale: str, *, hidden: bool = False) -> ColumnDict:
    col: ColumnDict = {
        "title": title,
        "description": description,
        "min": 0,
        "format": "{:,.0f}",
        "scale": scale,
    }
    if hidden:
        col["hidden"] = True
    return col


def _samples_alert(samples: list[str], singular_tail: str, plural_tail: str, level: str = "info") -> SectionAlert:
    if len(samples) == 1:
        message = f"**1 sample** {singular_tail}"
    else:
        message = f"**{len(samples)} samples** {plural_tail}"
    return SectionAlert(message=message, level=level, affected_samples=samples)


def parse_predict_report(raw: dict[str, Any], filename: str) -> dict[str, Any] | None:
    """Parse a decoded ccnv predict QC JSON dict into structured metrics."""
    read_metrics = raw.get("read_metrics")
    cnv_summary = raw.get("cnv_summary")
    if not isinstance(read_metrics, dict) or not isinstance(cnv_summary, dict):
        return None

    try:
        schema_version = raw["schema_version"]
        mode = raw["mode"]
        sample = raw["sample"]
        sex = raw["sex"]

        reads_examined = read_metrics["effective_reads_examined"]
        reads_kept = read_metrics["effective_reads_kept"]
        autosomal_reads_kept = read_metrics["autosomal_reads_kept"]
        sex_reads_kept = read_metrics["sex_reads_kept"]
        raw_drops = read_metrics["filter_drops"]
        filter_drops: dict[str, int] = {key: raw_drops[key] for key in FILTER_DROP_CATEGORIES}
        total_bins = read_metrics["total_bins"]
        usable_bins = read_metrics["usable_bins"]
        masked_bins = read_metrics["masked_bins"]
        mean_bin_count = read_metrics["mean_bin_count"]
        median_bin_count = read_metrics["median_bin_count"]
        lambda_gc = read_metrics["lambda_gc"]

        total_segments = cnv_summary["total_segments"]
        gain_calls = cnv_summary["gain_calls"]
        loss_calls = cnv_summary["loss_calls"]
        discordant_segments = cnv_summary["discordant_segments"]

        fragmentomics = raw["fragmentomics"]
        prenatal = raw["prenatal"]
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv predict QC report {filename}") from err

    metrics: dict[str, Any] = {
        "schema_version": schema_version,
        "mode": mode,
        "sex": sex,
        "effective_reads_examined": reads_examined,
        "effective_reads_kept": reads_kept,
        "pct_reads_kept": (100.0 * reads_kept / reads_examined) if reads_examined > 0 else None,
        "autosomal_reads_kept": autosomal_reads_kept,
        "sex_reads_kept": sex_reads_kept,
        "total_bins": total_bins,
        "usable_bins": usable_bins,
        "masked_bins": masked_bins,
        "pct_usable_bins": (100.0 * usable_bins / total_bins) if total_bins > 0 else None,
        "mean_bin_count": mean_bin_count,
        "median_bin_count": median_bin_count,
        "lambda_gc": lambda_gc,
        "total_segments": total_segments,
        "gain_calls": gain_calls,
        "loss_calls": loss_calls,
        "cnv_calls": gain_calls + loss_calls,
        "discordant_segments": discordant_segments,
    }
    for drop_key, drop_count in filter_drops.items():
        metrics[f"filter_drop_{drop_key}"] = drop_count

    frag_warnings: list[str] = []
    has_fragmentomics = fragmentomics is not None
    if has_fragmentomics:
        if not isinstance(fragmentomics, dict):
            raise KeyError(f"Invalid 'fragmentomics' object in ccnv predict QC report {filename}")
        try:
            raw_frag_warnings = fragmentomics["warnings"]
            frag_warnings = [FRAGMENTOMICS_WARNING_LABELS.get(w, w) for w in raw_frag_warnings]
            metrics.update(
                {
                    "frag_paired_end": "Yes" if fragmentomics["paired_end"] else "No",
                    "frag_total_paired_fragments": fragmentomics["total_paired_fragments"],
                    "frag_chromatosome_mode_bp": fragmentomics["chromatosome_mode_bp"],
                    "frag_core_shoulder_bp": fragmentomics["core_shoulder_bp"],
                    "frag_sizing_shift_bp": fragmentomics["sizing_shift_bp"],
                    "frag_self_referenced_peak_ratio": fragmentomics["self_referenced_peak_ratio"],
                    "frag_dinucleosome_fraction": fragmentomics["dinucleosome_fraction"],
                    "frag_high_mw_fraction": fragmentomics["high_mw_fraction"],
                    "frag_helical_10bp_amplitude": fragmentomics["helical_10bp_amplitude"],
                    "frag_motif_diversity_score": fragmentomics["motif_diversity_score"],
                    "frag_warnings": "; ".join(frag_warnings) if frag_warnings else None,
                }
            )
        except KeyError as err:
            raise KeyError(f"Missing required field {err} in ccnv predict QC report {filename}") from err

    has_prenatal = prenatal is not None
    ff_estimators: dict[str, float | None] = {}
    origin_summary: dict[str, int] = {}
    prenatal_warnings: list[str] = []
    sca_is_aneuploid = False
    low_ff_warning = False
    if has_prenatal:
        if not isinstance(prenatal, dict):
            raise KeyError(f"Invalid 'prenatal' object in ccnv predict QC report {filename}")
        try:
            gestation = prenatal["gestation"]
            fetal_sex = prenatal["fetal_sex"]
            fetal_sexes = prenatal["fetal_sexes"]
            sca = prenatal["sca"]
            twin = prenatal["twin"]

            sca_call = sca["call"]
            sca_is_aneuploid = bool(sca["is_aneuploid"])
            sca_confidence = sca["confidence"]
            sca_chrx_zscore = sca["chrx_zscore"]
            sca_ff_delta = sca["ff_delta"]

            if twin is not None:
                is_twin = bool(twin["is_twin"])
                twin_prob = twin["twin_probability"]
                twin_posteriors = twin["posteriors"]
                raw_twin_call = twin["call"]
                _ = (twin["fetal_sexes"], twin["confidence"], twin["male_ff"], twin["female_ff"])
            else:
                is_twin = gestation == "twin"
                twin_prob = None
                twin_posteriors = None
                raw_twin_call = None

            is_twin_gestation = gestation == "twin"
            fetal_sex_display = "/".join(fetal_sexes) if is_twin_gestation and fetal_sexes else fetal_sex
            twin_call = (
                (raw_twin_call or ("".join(fetal_sexes) if fetal_sexes else None)) if is_twin_gestation else None
            )
            twin_confidence = prenatal["twin_confidence"] if is_twin_gestation else None
            male_ff = prenatal["male_ff"] if is_twin_gestation else None
            female_ff = prenatal["female_ff"] if is_twin_gestation else None

            active_ff = prenatal["active_ff"]
            effective_ff = prenatal["effective_ff"]
            active_ff_se = prenatal["active_ff_se"]
            active_ff_source = prenatal["active_ff_source"]
            ffy = prenatal["ffy"]
            ffx = prenatal["ffx"]
            ffa = prenatal["ffa"]
            ff_size = prenatal["ff_size"]
            chrx_ratio = prenatal["chrx_ratio"]
            chry_score = prenatal["chry_score"]
            yfrac_threshold = prenatal["yfrac_threshold"]
            low_ff_warning = bool(prenatal["low_ff_warning"])
            prenatal_warnings = list(prenatal["warnings"])
            origin_summary = dict(prenatal["origin_summary"])
            lod_ff_35mb = prenatal["lod_ff_35mb"]
            lod_ff_3mb = prenatal["lod_ff_3mb"]
        except KeyError as err:
            raise KeyError(f"Missing required field {err} in ccnv predict QC report {filename}") from err

        ff_estimators = {
            "active_ff": active_ff,
            "effective_ff": effective_ff,
            "ffy": ffy,
            "ffx": ffx,
            "ffa": ffa,
            "ff_size": ff_size,
        }
        metrics.update(
            {
                "prenatal_fetal_sex": fetal_sex_display,
                "prenatal_gestation": gestation,
                "prenatal_active_ff": active_ff,
                "prenatal_effective_ff": effective_ff,
                "prenatal_active_ff_se": active_ff_se,
                "prenatal_active_ff_source": active_ff_source,
                "prenatal_ffy": ffy,
                "prenatal_ffx": ffx,
                "prenatal_ffa": ffa,
                "prenatal_ff_size": ff_size,
                "prenatal_chrx_ratio": chrx_ratio,
                "prenatal_chry_score": chry_score,
                "prenatal_yfrac_threshold": yfrac_threshold,
                "prenatal_sca_call": sca_call,
                "prenatal_sca_is_aneuploid": sca_is_aneuploid,
                "prenatal_sca_confidence": sca_confidence,
                "prenatal_sca_chrx_zscore": sca_chrx_zscore,
                "prenatal_sca_ff_delta": sca_ff_delta,
                "prenatal_is_twin": is_twin,
                "prenatal_twin_call": twin_call,
                "prenatal_twin_probability": twin_prob,
                "prenatal_twin_confidence": twin_confidence,
                "prenatal_male_ff": male_ff,
                "prenatal_female_ff": female_ff,
                "prenatal_low_ff_warning": low_ff_warning,
                "prenatal_warnings": "; ".join(prenatal_warnings) if prenatal_warnings else None,
                "prenatal_lod_ff_35mb": lod_ff_35mb,
                "prenatal_lod_ff_3mb": lod_ff_3mb,
            }
        )
        if twin_posteriors is not None:
            for post_key, post_val in twin_posteriors.items():
                metrics[f"prenatal_twin_posterior_{str(post_key).lower()}"] = post_val
        for orig_key, orig_count in origin_summary.items():
            metrics[f"prenatal_origin_{str(orig_key).lower()}"] = orig_count

    return {
        "sample": sample,
        "metrics": metrics,
        "filter_drops": filter_drops,
        "has_fragmentomics": has_fragmentomics,
        "fragmentomics_warnings": frag_warnings,
        "has_prenatal": has_prenatal,
        "ff_estimators": ff_estimators,
        "origin_summary": origin_summary,
        "prenatal_warnings": prenatal_warnings,
        "sca_is_aneuploid": sca_is_aneuploid,
        "low_ff_warning": low_ff_warning,
    }


def parse_ccnv_predict(module: BaseMultiqcModule) -> int:
    """Find ccnv predict QC JSON files, populate General Stats and sections, and export TSV data."""
    records: dict[str, dict[str, Any]] = {}

    for f in module.find_log_files("ccnv/predict"):
        if not f["f"]:
            continue
        try:
            raw = json.loads(f["f"])
        except json.JSONDecodeError as err:
            log.warning(f"Could not parse JSON in {f['fn']}: {err}")
            continue

        if not isinstance(raw, dict):
            log.warning(f"Skipping {f['fn']}: expected a JSON object")
            continue

        parsed = parse_predict_report(raw, f["fn"])
        if parsed is None:
            log.debug(f"Skipping {f['fn']}: not a ccnv predict QC report")
            continue

        sample = parsed["sample"]
        if isinstance(sample, str) and sample and sample != "SAMPLE":
            s_name = module.clean_s_name(sample, f)
        else:
            s_name = f["s_name"]

        if s_name in records:
            log.debug(f"Duplicate sample name found! Overwriting: {s_name}")

        module.add_data_source(f, s_name=s_name, section="predict")
        module.add_software_version(None, s_name)
        records[s_name] = parsed

    records = module.ignore_samples(records)
    if not records:
        return 0

    _add_general_stats(module, records)
    _add_summary_section(module, records)
    _add_filter_drops_section(module, records)
    _add_cnv_calls_section(module, records)
    _add_fragmentomics_section(module, records)
    _add_prenatal_sections(module, records)

    export_data = {s_name: _drop_none(rec["metrics"]) for s_name, rec in records.items()}
    module.write_data_file(export_data, "multiqc_ccnv_predict")

    return len(records)


def _add_general_stats(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "mode": {
            "title": "Mode",
            "description": "ccnv prediction mode (germline or prenatal)",
            "scale": False,
            "hidden": True,
        },
        "sex": {"title": "Sex", "description": "Predicted sample or fetal sex", "scale": False},
        "effective_reads_kept": {
            "title": "Kept Reads",
            "description": f"Effective target-contig reads kept ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Blues",
        },
        "pct_reads_kept": {
            "title": "% Kept",
            "description": "Percentage of examined target-contig reads kept",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "scale": "RdYlGn",
            "hidden": True,
        },
        "mean_bin_count": {
            "title": "Mean Bin Count",
            "description": "Mean read count per genomic bin",
            "min": 0,
            "scale": "Greens",
            "format": "{:,.1f}",
        },
        "lambda_gc": {
            "title": "Lambda GC",
            "description": "Genomic inflation factor of usable bin Z-scores (ideal ~1.0)",
            "min": 1.0,
            "scale": "YlOrRd",
            "format": "{:.3f}",
        },
        "cnv_calls": _int_col("CNV Calls", "Total called gain and loss segments", "OrRd"),
        "prenatal_active_ff": _proportion_pct_col(
            "Fetal Fraction", "Active prenatal fetal fraction estimate (%)", "Purples"
        ),
    }
    gs_headers = module.get_general_stats_headers(all_headers=headers)
    if gs_headers:
        gs_data = {s_name: _drop_none(rec["metrics"]) for s_name, rec in records.items()}
        module.general_stats_addcols(gs_data, gs_headers)


def _add_summary_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "mode": {"title": "Mode", "description": "Analysis mode", "scale": False},
        "sex": {"title": "Sex", "description": "Predicted sex", "scale": False},
        "effective_reads_examined": {
            "title": "Examined Reads",
            "description": f"Effective target-contig reads examined ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Blues",
        },
        "effective_reads_kept": {
            "title": "Kept Reads",
            "description": f"Effective target-contig reads kept ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Blues",
        },
        "pct_reads_kept": {
            "title": "% Kept",
            "description": "Percentage of examined reads kept",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "scale": "RdYlGn",
        },
        "autosomal_reads_kept": {
            "title": "Autosomal Reads",
            "description": f"Autosomal reads kept ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Blues",
            "hidden": True,
        },
        "sex_reads_kept": {
            "title": "Sex Chr Reads",
            "description": f"Sex chromosome reads kept ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Purples",
            "hidden": True,
        },
        "total_bins": _int_col("Total Bins", "Total genomic bins evaluated", "Greens", hidden=True),
        "usable_bins": _int_col("Usable Bins", "Unmasked bins used for normalization and segmentation", "Greens"),
        "masked_bins": _int_col("Masked Bins", "Bins excluded by reference or sample masking", "OrRd", hidden=True),
        "pct_usable_bins": {
            "title": "% Usable Bins",
            "description": "Percentage of total bins that are usable",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "scale": "RdYlGn",
        },
        "mean_bin_count": {
            "title": "Mean Bin Count",
            "description": "Mean read count per genomic bin",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "Greens",
        },
        "median_bin_count": {
            "title": "Median Bin Count",
            "description": "Median read count per genomic bin",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "Greens",
            "hidden": True,
        },
        "lambda_gc": {
            "title": "Lambda GC",
            "description": "Genomic inflation factor of usable bin Z-scores",
            "min": 1.0,
            "format": "{:.3f}",
            "scale": "YlOrRd",
        },
        "total_segments": _int_col("Total Segments", "Total genomic segments produced by PELT segmentation", "Blues"),
        "gain_calls": _int_col("Gain Calls", "Segments called as copy-number gains", "Blues"),
        "loss_calls": _int_col("Loss Calls", "Segments called as copy-number losses", "Reds"),
        "discordant_segments": _int_col(
            "Discordant Segments", "Segments flagged as discordant with expected ratio", "OrRd"
        ),
    }
    table_data = {s_name: _drop_none(rec["metrics"]) for s_name, rec in records.items()}
    module.add_section(
        name="Prediction Summary",
        anchor="ccnv-predict-summary",
        description="Read depth, bin usability, genomic inflation, and segment call metrics from <code>ccnv predict</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={"id": "ccnv-predict-summary-table", "title": "ccnv: Prediction Summary", "namespace": "ccnv"},
        ),
    )


def _add_filter_drops_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    plot_data = {
        s_name: rec["filter_drops"] for s_name, rec in records.items() if sum(rec["filter_drops"].values()) > 0
    }
    zero_samples = sorted(set(records) - set(plot_data))
    alert = (
        _samples_alert(
            zero_samples,
            "had zero filtered reads and is hidden from this plot.",
            "had zero filtered reads and are hidden from this plot.",
        )
        if zero_samples
        else None
    )
    module.add_section(
        name="Read Filter Drops",
        anchor="ccnv-predict-filter-drops",
        description="Target-contig reads excluded during alignment scanning by filter reason.",
        plot=(
            bargraph.plot(
                plot_data,
                FILTER_DROP_CATEGORIES,
                pconfig={
                    "id": "ccnv-predict-filter-drops-plot",
                    "title": "ccnv: Read Filter Drops",
                    "ylab": "Dropped Reads",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )


def _add_cnv_calls_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    plot_data = {
        s_name: {"gain_calls": rec["metrics"]["gain_calls"], "loss_calls": rec["metrics"]["loss_calls"]}
        for s_name, rec in records.items()
        if rec["metrics"]["cnv_calls"] > 0
    }
    zero_samples = sorted(set(records) - set(plot_data))
    alert = (
        _samples_alert(
            zero_samples,
            "had zero CNV gain or loss calls and is hidden from this plot.",
            "had zero CNV gain or loss calls and are hidden from this plot.",
        )
        if zero_samples
        else None
    )
    module.add_section(
        name="CNV Calls",
        anchor="ccnv-predict-cnv-calls",
        description="Called copy-number gain and loss segments per sample.",
        plot=(
            bargraph.plot(
                plot_data,
                CNV_CALL_CATEGORIES,
                pconfig={
                    "id": "ccnv-predict-cnv-calls-plot",
                    "title": "ccnv: CNV Calls",
                    "ylab": "Segments",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )


def _add_fragmentomics_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    frag_records = {s_name: rec for s_name, rec in records.items() if rec["has_fragmentomics"]}
    if not frag_records:
        return

    headers: dict[str, ColumnDict] = {
        "frag_paired_end": {
            "title": "Paired-End",
            "description": "Whether paired-end fragment metrics were recorded",
            "scale": False,
        },
        "frag_total_paired_fragments": {
            "title": "Paired Fragments",
            "description": f"Total paired fragments analyzed ({config.read_count_desc})",
            "shared_key": "read_count",
            "scale": "Blues",
        },
        "frag_chromatosome_mode_bp": {
            "title": "Chromatosome Mode",
            "description": "Modal fragment length around the chromatosome peak",
            "suffix": " bp",
            "format": "{:.1f}",
            "scale": "Blues",
        },
        "frag_core_shoulder_bp": {
            "title": "Core Shoulder",
            "description": "Nucleosome core shoulder position",
            "suffix": " bp",
            "format": "{:.1f}",
            "scale": "Blues",
        },
        "frag_sizing_shift_bp": {
            "title": "Sizing Shift",
            "description": "Fragment length shift relative to expected reference peak",
            "suffix": " bp",
            "format": "{:+.2f}",
            "scale": "RdBu",
        },
        "frag_self_referenced_peak_ratio": {
            "title": "Peak Ratio",
            "description": "Self-referenced short-to-mononucleosome peak ratio",
            "min": 0,
            "format": "{:.3f}",
            "scale": "Purples",
        },
        "frag_dinucleosome_fraction": _proportion_pct_col(
            "Dinucleosome %", "Percentage of fragments in the dinucleosome size range", "Blues"
        ),
        "frag_high_mw_fraction": _proportion_pct_col(
            "High MW %", "Percentage of high molecular weight fragments (>5% triggers leukocyte DNA warning)", "OrRd"
        ),
        "frag_helical_10bp_amplitude": {
            "title": "Helical 10bp Amp",
            "description": "10 bp helical periodicity amplitude",
            "min": 0,
            "format": "{:.6f}",
            "scale": "Greens",
            "hidden": True,
        },
        "frag_motif_diversity_score": {
            "title": "Motif Diversity",
            "description": "Normalized 4-mer fragment end-motif diversity score (0 to 1)",
            "min": 0,
            "max": 1,
            "format": "{:.4f}",
            "scale": "RdYlGn",
        },
        "frag_warnings": {"title": "Warnings", "description": "Pre-analytical fragmentomics warnings", "scale": False},
    }

    alerts: list[SectionAlert] = []
    warned = sorted(s_name for s_name, rec in frag_records.items() if rec["fragmentomics_warnings"])
    if warned:
        alerts.append(
            _samples_alert(
                warned,
                "triggered fragmentomics warnings (see Warnings column).",
                "triggered fragmentomics warnings (see Warnings column).",
                level="warning",
            )
        )
    missing = sorted(set(records) - set(frag_records))
    if missing:
        alerts.append(
            _samples_alert(
                missing,
                "did not include fragmentomics metadata.",
                "did not include fragmentomics metadata.",
            )
        )

    table_data = {s_name: _drop_none(rec["metrics"]) for s_name, rec in frag_records.items()}
    module.add_section(
        name="Fragmentomics",
        anchor="ccnv-predict-fragmentomics",
        description="Pre-analytical fragment size, nucleosome periodicity, and end-motif diversity metrics from <code>ccnv predict</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={"id": "ccnv-predict-fragmentomics-table", "title": "ccnv: Fragmentomics", "namespace": "ccnv"},
        ),
        alerts=alerts or None,
    )


def _add_prenatal_sections(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    prenatal_records = {s_name: rec for s_name, rec in records.items() if rec["has_prenatal"]}
    if not prenatal_records:
        return

    _add_prenatal_summary_table(module, prenatal_records)
    _add_prenatal_ff_plot(module, prenatal_records)
    _add_prenatal_origin_plot(module, prenatal_records)


def _add_prenatal_summary_table(module: BaseMultiqcModule, prenatal_records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "prenatal_fetal_sex": {
            "title": "Fetal Sex",
            "description": "Predicted fetal sex (or sex pair for twin pregnancies)",
            "scale": False,
        },
        "prenatal_gestation": {
            "title": "Gestation",
            "description": "Classified gestation type (singleton or twin)",
            "scale": False,
        },
        "prenatal_active_ff": _proportion_pct_col(
            "Active FF", "Active fetal fraction estimate used for calling", "Purples"
        ),
        "prenatal_effective_ff": _proportion_pct_col(
            "Effective FF", "Fragment-weighted effective fetal fraction", "Purples"
        ),
        "prenatal_active_ff_se": _proportion_pct_col(
            "Active FF SE", "Standard error of active fetal fraction estimate", "OrRd", max_val=None, hidden=True
        ),
        "prenatal_active_ff_source": {
            "title": "FF Source",
            "description": "Estimator source selected for active fetal fraction",
            "scale": False,
        },
        "prenatal_sca_call": {
            "title": "SCA Call",
            "description": "Sex chromosome aneuploidy classification",
            "scale": False,
        },
        "prenatal_sca_is_aneuploid_label": {
            "title": "SCA Aneuploid",
            "description": "Whether sex chromosome aneuploidy was detected",
            "scale": False,
        },
        "prenatal_sca_confidence": {
            "title": "SCA Confidence",
            "description": "Posterior confidence of SCA classification",
            "min": 0,
            "max": 1,
            "format": "{:.3f}",
            "scale": "RdYlGn",
        },
        "prenatal_sca_chrx_zscore": {
            "title": "ChrX Z-score",
            "description": "Chromosome X Z-score used in SCA classification",
            "format": "{:.2f}",
            "scale": "RdBu",
        },
        "prenatal_sca_ff_delta": _proportion_pct_col(
            "FF Delta",
            "Difference between chrX and chrY fetal fraction estimates",
            "RdBu",
            fmt="{:+.2f}",
            min_val=None,
            max_val=None,
            hidden=True,
        ),
        "prenatal_is_twin_label": {
            "title": "Is Twin",
            "description": "Whether sample was classified as a twin pregnancy",
            "scale": False,
        },
        "prenatal_twin_call": {
            "title": "Twin Call",
            "description": "Predicted twin sex pair (populated for twin pregnancies)",
            "scale": False,
            "hidden": True,
        },
        "prenatal_twin_probability": {
            "title": "Twin Prob",
            "description": "Twin model diagnostic probability",
            "min": 0,
            "max": 1,
            "format": "{:.3f}",
            "scale": "Blues",
            "hidden": True,
        },
        "prenatal_twin_confidence": {
            "title": "Twin Confidence",
            "description": "Posterior confidence of twin sex-pair call",
            "min": 0,
            "max": 1,
            "format": "{:.3f}",
            "scale": "RdYlGn",
            "hidden": True,
        },
        "prenatal_male_ff": _proportion_pct_col(
            "Male FF", "Estimated male fetus fraction in twin pregnancies", "Blues", hidden=True
        ),
        "prenatal_female_ff": _proportion_pct_col(
            "Female FF", "Estimated female fetus fraction in twin pregnancies", "Purples", hidden=True
        ),
        "prenatal_lod_ff_35mb": _proportion_pct_col(
            "LoD 35Mb", "Analytical limit of detection fetal fraction for 35 Mb events", "YlOrRd"
        ),
        "prenatal_lod_ff_3mb": _proportion_pct_col(
            "LoD 3Mb", "Analytical limit of detection fetal fraction for 3 Mb events", "YlOrRd"
        ),
        "prenatal_chrx_ratio": {
            "title": "ChrX Ratio",
            "description": "Normalized chromosome X coverage ratio",
            "format": "{:.4f}",
            "scale": "RdBu",
            "hidden": True,
        },
        "prenatal_chry_score": {
            "title": "ChrY Score",
            "description": "Chromosome Y MSY signal fraction",
            "min": 0,
            "format": "{:.6f}",
            "scale": "Blues",
            "hidden": True,
        },
        "prenatal_yfrac_threshold": {
            "title": "Y-Frac Threshold",
            "description": "Reference chrY fraction threshold for male fetal sex calling",
            "min": 0,
            "format": "{:.6f}",
            "scale": "Greys",
            "hidden": True,
        },
        "prenatal_low_ff_warning_label": {
            "title": "Low FF Warning",
            "description": "Whether fetal fraction fell below the warning threshold",
            "scale": False,
        },
        "prenatal_warnings": {
            "title": "Warnings",
            "description": "Prenatal QC warnings emitted by ccnv",
            "scale": False,
        },
    }

    table_data: dict[str, dict[str, Any]] = {}
    for s_name, rec in prenatal_records.items():
        row = _drop_none(rec["metrics"])
        row["prenatal_sca_is_aneuploid_label"] = "Yes" if rec["sca_is_aneuploid"] else "No"
        row["prenatal_is_twin_label"] = "Yes" if rec["metrics"]["prenatal_is_twin"] else "No"
        row["prenatal_low_ff_warning_label"] = "Yes" if rec["low_ff_warning"] else "No"
        table_data[s_name] = row

    alerts: list[SectionAlert] = []
    aneuploid = sorted(s_name for s_name, rec in prenatal_records.items() if rec["sca_is_aneuploid"])
    if aneuploid:
        alerts.append(
            _samples_alert(
                aneuploid,
                "flagged with a sex chromosome aneuploidy (SCA) call.",
                "flagged with sex chromosome aneuploidy (SCA) calls.",
                level="danger",
            )
        )
    warned = sorted(
        s_name for s_name, rec in prenatal_records.items() if rec["low_ff_warning"] or rec["prenatal_warnings"]
    )
    if warned:
        alerts.append(
            _samples_alert(
                warned,
                "triggered prenatal QC warnings (see Warnings column).",
                "triggered prenatal QC warnings (see Warnings column).",
                level="warning",
            )
        )

    module.add_section(
        name="Prenatal Summary",
        anchor="ccnv-predict-prenatal",
        description="Fetal fraction, sex chromosome aneuploidy (SCA), twin classification, and analytical limit-of-detection metrics from <code>ccnv predict --mode prenatal</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={"id": "ccnv-predict-prenatal-table", "title": "ccnv: Prenatal QC", "namespace": "ccnv"},
        ),
        alerts=alerts or None,
    )


def _add_prenatal_ff_plot(module: BaseMultiqcModule, prenatal_records: dict[str, dict[str, Any]]) -> None:
    plot_data: dict[str, dict[str, float]] = {}
    for s_name, rec in prenatal_records.items():
        sample_ff = {key: float(val) * 100.0 for key, val in rec["ff_estimators"].items() if val is not None}
        if any(val != 0.0 for val in sample_ff.values()):
            plot_data[s_name] = sample_ff

    missing = sorted(set(prenatal_records) - set(plot_data))
    alert = (
        _samples_alert(
            missing,
            "had no non-zero fetal fraction estimates to plot.",
            "had no non-zero fetal fraction estimates to plot.",
        )
        if missing
        else None
    )
    module.add_section(
        name="Prenatal Fetal Fraction Estimators",
        anchor="ccnv-predict-prenatal-ff",
        description="Comparison of fetal fraction estimates across active, effective, chrY, chrX, autosomal, and fragment-size channels.",
        plot=(
            bargraph.plot(
                plot_data,
                FF_ESTIMATOR_CATEGORIES,
                pconfig={
                    "id": "ccnv-predict-prenatal-ff-plot",
                    "title": "ccnv: Fetal Fraction Estimators",
                    "ylab": "Fetal Fraction (%)",
                    "stacking": "group",
                    "cpswitch": False,
                    "ymin": 0,
                    "tt_suffix": "%",
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )


def _add_prenatal_origin_plot(module: BaseMultiqcModule, prenatal_records: dict[str, dict[str, Any]]) -> None:
    plot_data: dict[str, dict[str, int]] = {}
    seen_keys: list[str] = []
    for s_name, rec in prenatal_records.items():
        counts = {k: v for k, v in rec["origin_summary"].items() if v > 0}
        if counts:
            plot_data[s_name] = counts
            for k in counts:
                if k not in seen_keys:
                    seen_keys.append(k)

    categories: dict[str, dict[str, str]] = {
        key: {"name": ORIGIN_LABELS.get(key, key.replace("_", " ").title())} for key in seen_keys
    }
    zero_samples = sorted(set(prenatal_records) - set(plot_data))
    alert = (
        _samples_alert(
            zero_samples,
            "had no prenatal segment origin calls and is hidden from this plot.",
            "had no prenatal segment origin calls and are hidden from this plot.",
        )
        if zero_samples
        else None
    )
    module.add_section(
        name="Prenatal Segment Origin",
        anchor="ccnv-predict-prenatal-origin",
        description="Breakdown of called prenatal CNV segments by predicted biological origin.",
        plot=(
            bargraph.plot(
                plot_data,
                categories,
                pconfig={
                    "id": "ccnv-predict-prenatal-origin-plot",
                    "title": "ccnv: Prenatal Segment Origin",
                    "ylab": "Segments",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )
