"""Shared constants, parsing helpers, and section builders for the ccnv MultiQC module."""

import json
import logging
from collections.abc import Iterator
from typing import Any

from multiqc import BaseMultiqcModule, config
from multiqc.plots import bargraph, table
from multiqc.plots.table_object import ColumnDict, ValueT
from multiqc.types import LoadedFileDict, SectionAlert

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

FRAGMENTOMICS_WARNING_LABELS: dict[str, str] = {
    "WARN_HIGH_LEUKOCYTE_DNA": "High leukocyte DNA (>5% HMW)",
}


def to_pct(val: ValueT) -> ValueT:
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return float(val) * 100.0
    return val


def drop_none(mapping: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in mapping.items() if v is not None}


def int_col(
    title: str,
    description: str,
    scale: str,
    *,
    suffix: str | None = None,
    hidden: bool = False,
) -> ColumnDict:
    col: ColumnDict = {
        "title": title,
        "description": description,
        "min": 0,
        "format": "{:,.0f}",
        "scale": scale,
    }
    if suffix is not None:
        col["suffix"] = suffix
    if hidden:
        col["hidden"] = True
    return col


def pct_col(title: str, description: str, scale: str, *, hidden: bool = False) -> ColumnDict:
    col: ColumnDict = {
        "title": title,
        "description": description,
        "min": 0,
        "max": 100,
        "suffix": "%",
        "format": "{:.2f}",
        "scale": scale,
    }
    if hidden:
        col["hidden"] = True
    return col


def read_count_col(
    title: str,
    description: str,
    scale: str = "Blues",
    *,
    hidden: bool = False,
) -> ColumnDict:
    col: ColumnDict = {
        "title": title,
        "description": f"{description} ({config.read_count_desc})",
        "shared_key": "read_count",
        "scale": scale,
    }
    if hidden:
        col["hidden"] = True
    return col


def proportion_pct_col(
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
        "modify": to_pct,
    }
    if min_val is not None:
        col["min"] = min_val
    if max_val is not None:
        col["max"] = max_val
    if hidden:
        col["hidden"] = True
    return col


def count_alert(
    items: list[str],
    singular_noun: str,
    plural_noun: str,
    singular_tail: str,
    plural_tail: str,
    level: str = "info",
) -> SectionAlert:
    if len(items) == 1:
        message = f"**1 {singular_noun}** {singular_tail}"
    else:
        message = f"**{len(items)} {plural_noun}** {plural_tail}"
    return SectionAlert(message=message, level=level, affected_samples=items)


def extract_run_version(raw: dict[str, Any]) -> str | None:
    """Extract ccnv tool version from optional run provenance metadata."""
    run = raw.get("run")
    if not isinstance(run, dict):
        return None
    version = run.get("version")
    if isinstance(version, str) and version.strip():
        return version.strip()
    return None


def strip_qc_suffix(name: str, suffixes: tuple[str, ...]) -> str:
    """Strip a canonical ccnv QC filename suffix when sample-name cleaning is enabled."""
    if not config.fn_clean_sample_names:
        return name
    for suffix in suffixes:
        if name.endswith(suffix):
            trimmed = name.removesuffix(suffix)
            return trimmed if trimmed else name
    return name


def resolve_sample_name(
    module: BaseMultiqcModule,
    f: LoadedFileDict[str],
    preferred: str | None,
    fallback_suffixes: tuple[str, ...],
    *,
    placeholder: str | None = None,
) -> str:
    """Resolve and clean a sample or reference name through MultiQC's clean_s_name."""
    if isinstance(preferred, str) and preferred and preferred != placeholder:
        return module.clean_s_name(preferred, f)
    base = strip_qc_suffix(f["fn"], fallback_suffixes)
    return module.clean_s_name(base, f)


def iter_json_reports(module: BaseMultiqcModule, sp_key: str) -> Iterator[tuple[LoadedFileDict[str], dict[str, Any]]]:
    """Yield decoded JSON objects for files matched by a ccnv search pattern."""
    for f in module.find_log_files(sp_key):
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
        yield f, raw


def parse_fragmentomics(raw_frag: Any, stage: str, filename: str) -> tuple[dict[str, Any], list[str]] | None:
    """Parse a ccnv fragmentomics QC block into flat metric columns and warning labels."""
    if raw_frag is None:
        return None
    if not isinstance(raw_frag, dict):
        raise KeyError(f"Invalid 'fragmentomics' object in ccnv {stage} QC report {filename}")
    try:
        raw_warnings = raw_frag["warnings"]
        warnings = [FRAGMENTOMICS_WARNING_LABELS.get(w, w) for w in raw_warnings]
        metrics: dict[str, Any] = {
            "frag_paired_end": "Yes" if raw_frag["paired_end"] else "No",
            "frag_total_paired_fragments": raw_frag["total_paired_fragments"],
            "frag_chromatosome_mode_bp": raw_frag["chromatosome_mode_bp"],
            "frag_core_shoulder_bp": raw_frag["core_shoulder_bp"],
            "frag_sizing_shift_bp": raw_frag["sizing_shift_bp"],
            "frag_self_referenced_peak_ratio": raw_frag["self_referenced_peak_ratio"],
            "frag_dinucleosome_fraction": raw_frag["dinucleosome_fraction"],
            "frag_high_mw_fraction": raw_frag["high_mw_fraction"],
            "frag_helical_10bp_amplitude": raw_frag["helical_10bp_amplitude"],
            "frag_motif_diversity_score": raw_frag["motif_diversity_score"],
            "frag_warnings": "; ".join(warnings) if warnings else None,
        }
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv {stage} QC report {filename}") from err
    return metrics, warnings


def add_filter_drops_section(
    module: BaseMultiqcModule,
    records: dict[str, dict[str, Any]],
    *,
    anchor: str,
    plot_id: str,
    section_name: str,
    plot_title: str,
) -> None:
    plot_data = {
        s_name: rec["filter_drops"] for s_name, rec in records.items() if sum(rec["filter_drops"].values()) > 0
    }
    zero_samples = sorted(set(records) - set(plot_data))
    alert = (
        count_alert(
            zero_samples,
            "sample",
            "samples",
            "had zero filtered reads and is hidden from this plot.",
            "had zero filtered reads and are hidden from this plot.",
        )
        if zero_samples
        else None
    )
    module.add_section(
        name=section_name,
        anchor=anchor,
        description="Target-contig reads excluded during alignment scanning by filter reason.",
        plot=(
            bargraph.plot(
                plot_data,
                FILTER_DROP_CATEGORIES,
                pconfig={
                    "id": plot_id,
                    "title": plot_title,
                    "ylab": "Dropped Reads",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )


def add_fragmentomics_section(
    module: BaseMultiqcModule,
    records: dict[str, dict[str, Any]],
    *,
    anchor: str,
    table_id: str,
    section_name: str,
    plot_title: str,
    command_label: str,
) -> None:
    frag_records = {s_name: rec for s_name, rec in records.items() if rec["has_fragmentomics"]}
    if not frag_records:
        return

    headers: dict[str, ColumnDict] = {
        "frag_paired_end": {
            "title": "Paired-End",
            "description": "Whether paired-end fragment metrics were recorded",
            "scale": False,
        },
        "frag_total_paired_fragments": read_count_col("Paired Fragments", "Total paired fragments analyzed"),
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
        "frag_dinucleosome_fraction": proportion_pct_col(
            "Dinucleosome %", "Percentage of fragments in the dinucleosome size range", "Blues"
        ),
        "frag_high_mw_fraction": proportion_pct_col(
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
            count_alert(
                warned,
                "sample",
                "samples",
                "triggered fragmentomics warnings (see Warnings column).",
                "triggered fragmentomics warnings (see Warnings column).",
                level="warning",
            )
        )
    missing = sorted(set(records) - set(frag_records))
    if missing:
        alerts.append(
            count_alert(
                missing,
                "sample",
                "samples",
                "did not include fragmentomics metadata.",
                "did not include fragmentomics metadata.",
            )
        )

    table_data = {s_name: drop_none(rec["metrics"]) for s_name, rec in frag_records.items()}
    module.add_section(
        name=section_name,
        anchor=anchor,
        description=(
            f"Pre-analytical fragment size, nucleosome periodicity, and end-motif diversity metrics from <code>{command_label}</code>."
        ),
        plot=table.plot(
            table_data,
            headers,
            pconfig={"id": table_id, "title": plot_title, "namespace": "ccnv"},
        ),
        alerts=alerts or None,
    )
