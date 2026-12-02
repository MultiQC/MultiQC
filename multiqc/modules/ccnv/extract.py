"""MultiQC submodule to parse QC JSON output from ccnv extract."""

import logging
from typing import Any

from multiqc import BaseMultiqcModule
from multiqc.plots import bargraph, table
from multiqc.plots.table_object import ColumnDict

from .common import (
    FILTER_DROP_CATEGORIES,
    add_filter_drops_section,
    add_fragmentomics_section,
    count_alert,
    drop_none,
    extract_run_version,
    int_col,
    iter_json_reports,
    parse_fragmentomics,
    pct_col,
    read_count_col,
    resolve_sample_name,
)

log = logging.getLogger(__name__)

READ_DISPOSITION_CATEGORIES: dict[str, dict[str, str]] = {
    "autosomal_reads_kept": {"name": "Autosomal Kept", "color": "#377eb8"},
    "sex_reads_kept": {"name": "Sex Chr Kept", "color": "#7570b3"},
    "other_reads_kept": {"name": "Other Contigs Kept", "color": "#4daf4a"},
    "mate_dedup_skipped": {"name": "Mate Dedup Skipped", "color": "#a6cee3"},
    "reads_filtered": {"name": "Filtered", "color": "#e41a1c"},
}


def parse_extract_report(raw: dict[str, Any], filename: str) -> dict[str, Any] | None:
    """Parse a decoded ccnv extract QC JSON dict into structured metrics."""
    read_metrics = raw.get("read_metrics")
    if (
        not isinstance(read_metrics, dict)
        or "cnv_summary" in raw
        or "num_bins" not in raw
        or "mate_dedup_skipped" not in read_metrics
    ):
        return None

    try:
        schema_version = raw["schema_version"]
        sample = raw["sample"]
        bin_size = raw["bin_size"]
        paired_end = bool(raw["paired_end"])
        contigs = raw["contigs"]
        num_bins = raw["num_bins"]
        fragmentomics = raw["fragmentomics"]

        reads_seen = read_metrics["reads_seen"]
        reads_kept = read_metrics["reads_kept"]
        mate_dedup_skipped = read_metrics["mate_dedup_skipped"]
        reads_filtered = read_metrics["reads_filtered"]
        effective_reads_examined = read_metrics["effective_reads_examined"]
        effective_reads_kept = read_metrics["effective_reads_kept"]
        autosomal_reads_kept = read_metrics["autosomal_reads_kept"]
        sex_reads_kept = read_metrics["sex_reads_kept"]
        filter_drops: dict[str, int] = {key: read_metrics[f"filter_{key}"] for key in FILTER_DROP_CATEGORIES}
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv extract QC report {filename}") from err

    metrics: dict[str, Any] = {
        "schema_version": schema_version,
        "paired_end": "Yes" if paired_end else "No",
        "bin_size": bin_size,
        "contigs": contigs,
        "num_bins": num_bins,
        "reads_seen": reads_seen,
        "reads_kept": reads_kept,
        "mate_dedup_skipped": mate_dedup_skipped,
        "reads_filtered": reads_filtered,
        "effective_reads_examined": effective_reads_examined,
        "effective_reads_kept": effective_reads_kept,
        "pct_reads_kept": (
            (100.0 * effective_reads_kept / effective_reads_examined) if effective_reads_examined > 0 else None
        ),
        "pct_reads_filtered": (100.0 * reads_filtered / reads_seen) if reads_seen > 0 else None,
        "pct_mate_dedup": (100.0 * mate_dedup_skipped / reads_seen) if reads_seen > 0 else None,
        "autosomal_reads_kept": autosomal_reads_kept,
        "sex_reads_kept": sex_reads_kept,
    }
    for drop_key, drop_count in filter_drops.items():
        metrics[f"filter_drop_{drop_key}"] = drop_count

    frag_parsed = parse_fragmentomics(fragmentomics, "extract", filename)
    has_fragmentomics = frag_parsed is not None
    frag_warnings: list[str] = []
    if frag_parsed is not None:
        frag_metrics, frag_warnings = frag_parsed
        metrics.update(frag_metrics)

    read_disposition: dict[str, int] = {
        "autosomal_reads_kept": autosomal_reads_kept,
        "sex_reads_kept": sex_reads_kept,
        "other_reads_kept": max(0, reads_kept - autosomal_reads_kept - sex_reads_kept),
        "mate_dedup_skipped": mate_dedup_skipped,
        "reads_filtered": reads_filtered,
    }

    return {
        "sample": sample,
        "version": extract_run_version(raw),
        "metrics": metrics,
        "read_disposition": read_disposition,
        "filter_drops": filter_drops,
        "has_fragmentomics": has_fragmentomics,
        "fragmentomics_warnings": frag_warnings,
    }


def parse_ccnv_extract(module: BaseMultiqcModule) -> int:
    """Find ccnv extract QC JSON files, populate General Stats and sections, and export TSV data."""
    records: dict[str, dict[str, Any]] = {}

    for f, raw in iter_json_reports(module, "ccnv/extract"):
        parsed = parse_extract_report(raw, f["fn"])
        if parsed is None:
            log.debug(f"Skipping {f['fn']}: not a ccnv extract QC report")
            continue

        s_name = resolve_sample_name(
            module,
            f,
            parsed["sample"],
            (".ccnv.extract_qc.json", ".ccnv.extract_qc", "_qc.json", "_qc"),
            placeholder="SAMPLE",
        )

        if s_name in records:
            log.debug(f"Duplicate extract sample name found! Overwriting: {s_name}")

        module.add_data_source(f, s_name=s_name, section="extract")
        module.add_software_version(parsed["version"], s_name)
        records[s_name] = parsed

    records = module.ignore_samples(records)
    if not records:
        return 0

    _add_general_stats(module, records)
    _add_summary_section(module, records)
    _add_read_disposition_section(module, records)
    add_filter_drops_section(
        module,
        records,
        anchor="ccnv-extract-filter-drops",
        plot_id="ccnv-extract-filter-drops-plot",
        section_name="Extract Read Filter Drops",
        plot_title="ccnv: Extract Read Filter Drops",
    )
    add_fragmentomics_section(
        module,
        records,
        anchor="ccnv-extract-fragmentomics",
        table_id="ccnv-extract-fragmentomics-table",
        section_name="Extract Fragmentomics",
        plot_title="ccnv: Extract Fragmentomics",
        command_label="ccnv extract",
    )

    export_data = {s_name: drop_none(rec["metrics"]) for s_name, rec in records.items()}
    module.write_data_file(export_data, "multiqc_ccnv_extract")

    return len(records)


def _add_general_stats(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "reads_kept": read_count_col("Kept Reads", "Target-contig reads kept during extraction"),
        "pct_reads_filtered": pct_col(
            "% Filtered", "Percentage of target-contig reads excluded by quality filters", "OrRd"
        ),
        "reads_seen": read_count_col("Reads Seen", "Total target-contig reads scanned", hidden=True),
        "reads_filtered": read_count_col(
            "Filtered Reads", "Target-contig reads dropped by quality filters", "OrRd", hidden=True
        ),
        "mate_dedup_skipped": read_count_col(
            "Mate Dedup Skipped",
            "Paired-end mates skipped by fragment midpoint deduplication",
            "Purples",
            hidden=True,
        ),
        "pct_reads_kept": pct_col(
            "% Kept",
            "Percentage of examined target-contig reads kept (including mate deduplication)",
            "RdYlGn",
            hidden=True,
        ),
        "bin_size": int_col("Bin Size", "Genomic bin size in base pairs", "Greens", suffix=" bp", hidden=True),
    }
    gs_headers = module.get_general_stats_headers(all_headers=headers)
    if gs_headers:
        gs_data = {s_name: drop_none(rec["metrics"]) for s_name, rec in records.items()}
        module.general_stats_addcols(gs_data, gs_headers, namespace="extract")


def _add_summary_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "paired_end": {
            "title": "Paired-End",
            "description": "Whether the extracted alignment was processed as paired-end",
            "scale": False,
        },
        "bin_size": int_col("Bin Size", "Genomic bin size in base pairs", "Blues", suffix=" bp"),
        "contigs": int_col("Contigs", "Number of target contigs binned", "Greens"),
        "num_bins": int_col("Bins", "Total genomic bins written to sample file", "Greens"),
        "reads_seen": read_count_col("Reads Seen", "Total target-contig reads scanned"),
        "reads_kept": read_count_col("Kept Reads", "Target-contig reads kept after filtering and mate deduplication"),
        "mate_dedup_skipped": read_count_col(
            "Mate Dedup Skipped", "Paired-end mates skipped by fragment midpoint deduplication", "Purples"
        ),
        "reads_filtered": read_count_col("Filtered Reads", "Target-contig reads excluded by quality filters", "OrRd"),
        "pct_reads_filtered": pct_col(
            "% Filtered", "Percentage of target-contig reads excluded by quality filters", "OrRd"
        ),
        "pct_reads_kept": pct_col("% Kept", "Percentage of examined target-contig reads kept", "RdYlGn", hidden=True),
        "pct_mate_dedup": pct_col(
            "% Mate Dedup", "Percentage of scanned reads skipped by mate deduplication", "Purples", hidden=True
        ),
        "autosomal_reads_kept": read_count_col("Autosomal Reads", "Autosomal reads kept"),
        "sex_reads_kept": read_count_col("Sex Chr Reads", "Sex chromosome reads kept", "Purples"),
        "effective_reads_examined": read_count_col(
            "Examined Reads", "Effective target-contig reads examined", hidden=True
        ),
        "effective_reads_kept": read_count_col("Effective Kept", "Effective target-contig reads kept", hidden=True),
    }
    table_data = {s_name: drop_none(rec["metrics"]) for s_name, rec in records.items()}
    module.add_section(
        name="Extract Summary",
        anchor="ccnv-extract-summary",
        description="Alignment binning parameters and target-contig read accounting from <code>ccnv extract</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={"id": "ccnv-extract-summary-table", "title": "ccnv: Extract Summary", "namespace": "ccnv"},
        ),
    )


def _add_read_disposition_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    plot_data = {
        s_name: rec["read_disposition"] for s_name, rec in records.items() if sum(rec["read_disposition"].values()) > 0
    }
    zero_samples = sorted(set(records) - set(plot_data))
    alert = (
        count_alert(
            zero_samples,
            "sample",
            "samples",
            "had zero target-contig reads and is hidden from this plot.",
            "had zero target-contig reads and are hidden from this plot.",
        )
        if zero_samples
        else None
    )
    module.add_section(
        name="Extract Read Disposition",
        anchor="ccnv-extract-read-disposition",
        description="Breakdown of scanned target-contig reads into kept autosomal/sex reads, mate-deduplicated mates, and filtered reads.",
        plot=(
            bargraph.plot(
                plot_data,
                READ_DISPOSITION_CATEGORIES,
                pconfig={
                    "id": "ccnv-extract-read-disposition-plot",
                    "title": "ccnv: Extract Read Disposition",
                    "ylab": "Reads",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )
