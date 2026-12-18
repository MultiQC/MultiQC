"""MultiQC submodule to parse QC JSON output from ccnv ref-gc."""

import logging
from typing import Any

from multiqc import BaseMultiqcModule
from multiqc.plots import bargraph, table
from multiqc.plots.table_object import ColumnDict

from .common import (
    count_alert,
    drop_none,
    extract_run_version,
    int_col,
    iter_json_reports,
    parse_schema_version,
    pct_col,
    proportion_pct_col,
    require_int,
)

log = logging.getLogger(__name__)

GC_BIN_STATUS_CATEGORIES: dict[str, dict[str, str]] = {
    "valid_bins": {"name": "Valid", "color": "#4daf4a"},
    "masked_bins": {"name": "Masked", "color": "#999999"},
}


def parse_ref_gc_report(raw: dict[str, Any], filename: str) -> dict[str, Any]:
    """Parse a decoded ccnv ref-gc QC JSON dict into structured metrics."""
    schema_version = parse_schema_version(raw, "ref-gc", filename)
    try:
        bin_size = require_int(raw["bin_size"], "bin_size", "ref-gc", filename)
        contigs = require_int(raw["contigs"], "contigs", "ref-gc", filename)
        num_bins = require_int(raw["num_bins"], "num_bins", "ref-gc", filename)
        valid_bins = require_int(raw["valid_bins"], "valid_bins", "ref-gc", filename)
        masked_bins = require_int(raw["masked_bins"], "masked_bins", "ref-gc", filename)
        raw_mean_gc = raw["mean_gc"]
        contig_lengths = raw["contig_lengths"]
    except KeyError as err:
        raise KeyError(f"Missing required field {err} in ccnv ref-gc QC report {filename}") from err

    if raw_mean_gc is not None and (isinstance(raw_mean_gc, bool) or not isinstance(raw_mean_gc, (int, float))):
        raise TypeError(f"Invalid 'mean_gc' in ccnv ref-gc QC report {filename}")
    mean_gc = float(raw_mean_gc) if raw_mean_gc is not None else None

    if not isinstance(contig_lengths, dict):
        raise TypeError(f"Invalid 'contig_lengths' object in ccnv ref-gc QC report {filename}")
    total_length_bp = 0
    for contig, length in contig_lengths.items():
        total_length_bp += require_int(length, f"contig_lengths.{contig}", "ref-gc", filename)

    pct_valid_bins = (100.0 * valid_bins / num_bins) if num_bins > 0 else None
    pct_masked_bins = (100.0 * masked_bins / num_bins) if num_bins > 0 else None

    metrics: dict[str, Any] = {
        "schema_version": schema_version,
        "bin_size": bin_size,
        "contigs": contigs,
        "total_length_bp": total_length_bp,
        "num_bins": num_bins,
        "valid_bins": valid_bins,
        "masked_bins": masked_bins,
        "pct_valid_bins": pct_valid_bins,
        "pct_masked_bins": pct_masked_bins,
        "mean_gc": mean_gc,
    }

    return {
        "version": extract_run_version(raw),
        "metrics": metrics,
    }


def parse_ccnv_ref_gc(module: BaseMultiqcModule) -> int:
    """Find ccnv ref-gc QC JSON files, add sections, and export TSV data."""
    records: dict[str, dict[str, Any]] = {}

    for f, raw in iter_json_reports(module, "ccnv/ref_gc"):
        parsed = parse_ref_gc_report(raw, f["fn"])
        track_name = f["s_name"]

        if track_name in records:
            log.debug(f"Duplicate ref-gc track name found! Overwriting: {track_name}")

        module.add_data_source(f, s_name=track_name, section="ref_gc")
        module.add_software_version(parsed["version"], track_name)
        records[track_name] = parsed

    records = module.ignore_samples(records)
    if not records:
        return 0

    _add_summary_section(module, records)
    _add_bin_status_section(module, records)

    export_data = {track_name: drop_none(rec["metrics"]) for track_name, rec in records.items()}
    module.write_data_file(export_data, "multiqc_ccnv_ref_gc")
    return len(records)


def _add_summary_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    headers: dict[str, ColumnDict] = {
        "bin_size": int_col("Bin Size", "Genomic bin size in base pairs", "Blues", suffix=" bp"),
        "contigs": int_col("Contigs", "Number of contigs included in GC track", "Greens"),
        "total_length_bp": int_col("Total Length", "Combined length of contigs in GC track", "Blues", suffix=" bp"),
        "num_bins": int_col("Total Bins", "Total genomic bins in GC track", "Blues"),
        "valid_bins": int_col("Valid Bins", "Unmasked bins with valid GC content", "Greens"),
        "masked_bins": int_col("Masked Bins", "Bins masked due to N bases or insufficient valid sequence", "OrRd"),
        "pct_valid_bins": pct_col("Valid %", "Percentage of GC track bins unmasked", "RdYlGn"),
        "pct_masked_bins": pct_col("Masked %", "Percentage of GC track bins masked", "OrRd", hidden=True),
        "mean_gc": proportion_pct_col("Mean GC", "Mean GC content across unmasked bins", "YlGnBu"),
    }

    no_valid = sorted(track_name for track_name, rec in records.items() if rec["metrics"]["valid_bins"] == 0)
    alert = (
        count_alert(
            no_valid,
            "had zero unmasked valid bins (no finite mean GC).",
            noun="GC track",
            level="warning",
        )
        if no_valid
        else None
    )

    table_data = {track_name: drop_none(rec["metrics"]) for track_name, rec in records.items()}
    module.add_section(
        name="Reference GC Track Summary",
        anchor="ccnv-ref-gc-summary",
        description="Reference FASTA binning layout, bin masking, and mean GC content from <code>ccnv ref-gc</code>.",
        plot=table.plot(
            table_data,
            headers,
            pconfig={
                "id": "ccnv-ref-gc-summary-table",
                "title": "ccnv: Reference GC Track Summary",
                "namespace": "ccnv",
                "col1_header": "GC Track",
            },
        ),
        alerts=alert,
    )


def _add_bin_status_section(module: BaseMultiqcModule, records: dict[str, dict[str, Any]]) -> None:
    plot_data = {
        track_name: {
            "valid_bins": rec["metrics"]["valid_bins"],
            "masked_bins": rec["metrics"]["masked_bins"],
        }
        for track_name, rec in records.items()
        if rec["metrics"]["num_bins"] > 0
    }
    empty_tracks = sorted(set(records) - set(plot_data))
    alert = (
        count_alert(
            empty_tracks,
            "had zero bins and is hidden from this plot.",
            "had zero bins and are hidden from this plot.",
            noun="GC track",
        )
        if empty_tracks
        else None
    )

    module.add_section(
        name="Reference GC Track Bin Status",
        anchor="ccnv-ref-gc-bins",
        description="Distribution of valid and masked genomic bins per pre-parsed GC track.",
        plot=(
            bargraph.plot(
                plot_data,
                GC_BIN_STATUS_CATEGORIES,
                pconfig={
                    "id": "ccnv-ref-gc-bins-plot",
                    "title": "ccnv: Reference GC Track Bin Status",
                    "ylab": "Bins",
                    "cpswitch": True,
                },
            )
            if plot_data
            else None
        ),
        alerts=alert,
    )
