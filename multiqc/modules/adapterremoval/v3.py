import re
from typing import Any

# Read types in the "output" blocks of a v3 report. A block is null when the read type does not apply to
# the run, e.g. "merged" without --merge or "singleton" for single-end data.
READ_TYPES = ("read1", "read2", "merged", "singleton", "discarded")

# Read types mapped to the names used for the v2 length distributions
LENGTH_DISTRIBUTION_KEYS = {
    "read1": "mate1",
    "read2": "mate2",
    "merged": "collapsed",
    "singleton": "singleton",
    "discarded": "discarded",
}


def clean_version(version: str) -> str:
    """Drop the build hash, e.g. `3.0.0-9765e930` or `3.0.2+9765e930`."""
    match = re.search(r"\d+\.\d+\.\d+(?:-alpha\d+)?", version)
    return match.group() if match else version


def percentage(count: int, total: int) -> float:
    return 100.0 * count / total if total else 0.0


def parse_run_stats(report: dict[str, Any]) -> dict[str, float]:
    """
    Statistics that AdapterRemoval only reports for the run as a whole, also when demultiplexing.
    """
    stats: dict[str, float] = {"input_reads": report["summary"]["input"]["reads"]}

    # Only reads that were assigned to a sample are trimmed when demultiplexing
    processed_reads = report["summary"]["input"]["reads"]
    if report["demultiplexing"] is not None:
        processed_reads = report["demultiplexing"]["assigned_reads"]

    # Null for --report-only and --demultiplex-only
    if report["processing"] is not None:
        trimmed_reads = {step["step"]: step["reads"] for step in report["processing"]}["adapters"]
        stats["aligned_total"] = trimmed_reads
        stats["percent_aligned"] = percentage(trimmed_reads, processed_reads)

    return stats


def parse_filters(report: dict[str, Any]) -> dict[str, int]:
    """
    Number of reads discarded by each of the enabled filters. Reads are discarded by the first filter that
    they fail, so the counts add up to the total number of discarded reads.
    """
    return {step["step"]: step["reads"] for step in report["processing"] or [] if step["action"] == "filter"}


def parse_output_stats(output: dict[str, Any]) -> dict[str, float]:
    """
    Fate of the input reads of one sample. Uses `input_reads`, which counts both mates of a merged pair,
    so that the categories add up to the number of reads that were processed.
    """
    reads = {key: output[key]["input_reads"] for key in READ_TYPES if output[key] is not None}
    total = sum(reads.values())

    stats: dict[str, float] = {}
    if "read2" in reads:
        stats["paired_reads"] = reads["read1"] + reads["read2"]
    else:
        stats["single_end_reads"] = reads["read1"]
    if "merged" in reads:
        stats["merged_reads"] = reads["merged"]
        stats["percent_collapsed"] = percentage(reads["merged"], total)
    if "singleton" in reads:
        stats["singleton_reads"] = reads["singleton"]
    if "discarded" in reads:
        stats["discarded_reads"] = reads["discarded"]
        stats["percent_discarded"] = percentage(reads["discarded"], total)

    return stats


def parse_length_distributions(output: dict[str, Any]) -> dict[str, dict[int, int]]:
    """
    Number of output reads by length, for each read type and for all of them together.
    """
    distributions = {
        name: dict(enumerate(output[key]["lengths"]))
        for key, name in LENGTH_DISTRIBUTION_KEYS.items()
        if output[key] is not None
    }
    max_length = max(len(counts) for counts in distributions.values())
    distributions["all"] = {
        length: sum(counts.get(length, 0) for counts in distributions.values()) for length in range(max_length)
    }
    return distributions
