"""Parse riker `error` outputs (error-mismatch.txt, error-indel.txt, error-overlap.txt).

Each file has one row per (stratifier, covariate) combination, e.g. error rate by base
quality ('bq') or by read cycle. The row where both are 'all' holds the overall metrics for
the sample. Those are reported for every file, and mismatches are also plotted by read cycle.

"""

import logging
from collections import defaultdict
from collections.abc import Callable
from typing import Any

from multiqc.plots import bargraph, linegraph
from multiqc.plots.bargraph import BarPlotConfig

from .util import read_tsv, to_float, to_int

log = logging.getLogger(__name__)


def parse_reports(module):
    parsed_samples = set()
    parsed_samples |= _parse_mismatch(module)
    parsed_samples |= _parse_indel(module)
    parsed_samples |= _parse_overlap(module)
    return parsed_samples


def _is_overall_row(row) -> bool:
    """The `all / all` row holds the overall (unstratified) metrics for a sample."""
    return row["stratifier"] == "all" and row["covariate"] == "all"


def _read_overall_rows(
    module,
    search_key: str,
    section: str,
    columns: dict[str, tuple[str, Callable]],
) -> dict[str, dict[str, Any]]:
    """
    Collect the overall (`all / all`) row for each sample from one kind of error file.

    `columns` maps the key stored in MultiQC to (riker column name, parser). The stored key
    can differ from riker's column name: the mismatch and indel files both have a `q_score`
    column, and they share the General Stats namespace, so the indel one is renamed.
    """
    data_by_sample: dict[str, dict[str, Any]] = {}

    for f in module.find_log_files(search_key, filehandles=True):
        for row in read_tsv(f["f"], source=f["fn"]):
            try:
                sample = row["sample"]
                # skip the stratified rows, only the overall row is used for the summary.
                if not sample or not _is_overall_row(row):
                    continue
                values = {key: parse(row[col]) for key, (col, parse) in columns.items()}
            except KeyError as e:
                raise KeyError(f"riker: column {e} not found in {f['fn']}") from e
            except (TypeError, ValueError) as e:
                log.warning(f"riker: skipping row in {f['fn']} for sample {sample}: {e}")
                continue
            s_name = module.clean_s_name(sample, f)
            data_by_sample[s_name] = values
            module.add_data_source(f, s_name, section=section)

    return module.ignore_samples(data_by_sample)


def _pct(x):
    """riker reports error rates as fractions; MultiQC shows them as percentages."""
    return x * 100.0 if x is not None else None


def _parse_mismatch(module) -> set:
    data_by_sample = _read_overall_rows(
        module,
        "riker/error_mismatch",
        section="error_mismatch",
        columns={
            "total_bases": ("total_bases", to_int),
            "error_bases": ("error_bases", to_int),
            "frac_error": ("frac_error", to_float),
            "q_score": ("q_score", to_float),
        },
    )
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    headers = {
        "frac_error": {
            "title": "Mismatch rate",
            "description": "Percentage of aligned bases that mismatch the reference (riker error)",
            "min": 0,
            "suffix": "%",
            "modify": _pct,
            "format": "{:,.3f}",
            "scale": "OrRd",
        },
        "q_score": {
            "title": "Mismatch Q",
            "description": "Mismatch error rate as a Phred-scaled quality score (higher is better)",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "RdYlGn",
            # same information as the mismatch rate, so it is hidden by default.
            "hidden": True,
        },
    }
    module.general_stats_addcols(data_by_sample, headers, namespace="error")
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_mismatch")
    _plot_mismatch_by_cycle(module, samples=set(data_by_sample))
    return set(data_by_sample.keys())


def _read_mismatch_by_cycle(module, samples: set[str]) -> dict[str, dict[int, float]]:
    """
    Collect the mismatch percentage at each cycle, with read 1 and read 2 as separate samples.

    The `cycle` rows combine both reads, so they are only used if a sample has no `read_num,cycle`
    rows. That is the case for unpaired reads, because riker gives them no read number.
    """
    data_by_sample: dict[str, dict[int, float]] = {}

    for f in module.find_log_files("riker/error_mismatch", filehandles=True):
        rows_by_sample: dict[str, dict[str, dict[int, float]]] = defaultdict(lambda: defaultdict(dict))
        for row in read_tsv(f["f"], source=f["fn"]):
            if row["stratifier"] not in ("cycle", "read_num,cycle"):
                continue
            sample = row["sample"]
            read, _, cycle = row["covariate"].rpartition(",")
            try:
                rate = 100.0 * to_int(row["error_bases"]) / to_int(row["total_bases"])
                rows_by_sample[sample][read][to_int(cycle)] = rate
            except ValueError as e:
                log.warning(f"riker: skipping row in {f['fn']} for sample {sample}: {e}")

        for sample, by_read in rows_by_sample.items():
            s_name = module.clean_s_name(sample, f)
            if s_name not in samples:
                continue
            both_reads = by_read.pop("", {})
            for read, by_cycle in by_read.items() or [("", both_reads)]:
                # riker sorts the cycles as text: 1, 10, 100, 101.
                data_by_sample[f"{s_name}_{read}" if read else s_name] = dict(sorted(by_cycle.items()))

    return data_by_sample


def _plot_mismatch_by_cycle(module, samples: set[str]) -> None:
    data_by_sample = _read_mismatch_by_cycle(module, samples)
    if not data_by_sample:
        return

    pconfig = {
        "id": f"{module.anchor}_error_mismatch_by_cycle",
        "title": f"{module.name}: Mismatch rate by cycle",
        "ylab": "Mismatch rate (%)",
        "xlab": "Cycle",
        "x_decimals": False,
        "ymin": 0,
        "tt_label": "<b>cycle {point.x}</b>: {point.y:.4f} %",
    }
    module.add_section(
        name="Mismatch rate by cycle",
        anchor=f"{module.anchor}-error-mismatch-by-cycle",
        description=(
            "Percentage of aligned bases that mismatch the reference at each cycle, from riker's `error` tool. "
            "Read 1 and read 2 are shown as separate samples."
        ),
        helptext="""
            Riker compares each aligned base to the reference, and counts the mismatches at each
            cycle of the read. Cycle 1 is the first base that was sequenced, also for reads that
            align to the reverse strand.

            The rate usually goes up toward the end of the read, as the base quality goes down. A
            high rate in the first few cycles can come from DNA damage or from end repair during
            library preparation. A spike at a single cycle can be a problem with the sequencing run.

            Real variants are counted as mismatches too, unless they are excluded with `--vcf`. They
            raise the rate at all cycles by about the same amount.
        """,
        plot=linegraph.plot(data_by_sample, pconfig),
    )
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_mismatch_by_cycle")


def _parse_indel(module) -> set:
    data_by_sample = _read_overall_rows(
        module,
        "riker/error_indel",
        section="error_indel",
        columns={
            "indel_total_bases": ("total_bases", to_int),
            "num_insertions": ("num_insertions", to_int),
            "num_inserted_bases": ("num_inserted_bases", to_int),
            "num_deletions": ("num_deletions", to_int),
            "num_deleted_bases": ("num_deleted_bases", to_int),
            "frac_indel_error": ("frac_indel_error", to_float),
            "indel_q_score": ("q_score", to_float),
        },
    )
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    headers = {
        "frac_indel_error": {
            "title": "Indel rate",
            "description": "Insertion + deletion events per aligned base, as a percentage (riker error)",
            "min": 0,
            "suffix": "%",
            "modify": _pct,
            # indel rates are usually ~10x lower than mismatch rates, so show more decimals.
            "format": "{:,.4f}",
            "scale": "OrRd",
        },
        "indel_q_score": {
            "title": "Indel Q",
            "description": "Indel error rate as a Phred-scaled quality score (higher is better)",
            "min": 0,
            "format": "{:,.1f}",
            "scale": "RdYlGn",
            "hidden": True,
        },
    }
    module.general_stats_addcols(data_by_sample, headers, namespace="error")
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_indel")
    return set(data_by_sample.keys())


# Overlap disagreement categories: (riker column, label).
_OVERLAP_CATEGORIES = [
    ("bases_mismatching_ref_and_mate", "Read differs from mate and reference"),
    ("bases_matching_mate_but_not_ref", "Read and mate agree, differ from reference"),
    ("bases_in_three_way_disagreement", "Read, mate and reference all differ"),
]


def _parse_overlap(module) -> set:
    columns: dict[str, tuple[str, Callable]] = {"overlapping_read_bases": ("overlapping_read_bases", to_int)}
    columns.update({col: (col, to_int) for col, _ in _OVERLAP_CATEGORIES})
    data_by_sample = _read_overall_rows(module, "riker/error_overlap", section="error_overlap", columns=columns)
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    # Plot each category as a percentage of overlapping bases. Raw counts would make samples
    # with deeper coverage look worse, so normalize them to compare samples fairly.
    bar_data: dict[str, dict[str, float]] = {}
    for s_name, row in data_by_sample.items():
        total = row["overlapping_read_bases"]
        if not total:
            continue
        bar_data[s_name] = {col: 100.0 * row[col] / total for col, _ in _OVERLAP_CATEGORIES}

    if bar_data:
        cats = {col: {"name": label} for col, label in _OVERLAP_CATEGORIES}
        pconfig = BarPlotConfig(
            id=f"{module.anchor}_error_overlap",
            title=f"{module.name}: Overlapping read pair disagreements",
            ylab="% of overlapping bases",
            cpswitch=False,
            tt_decimals=4,
            tt_suffix="%",
        )
        module.add_section(
            name="Overlapping read pair errors",
            anchor=f"{module.anchor}-error-overlap",
            description=(
                "Where the two reads of a pair overlap, each base is checked against both the mate "
                "and the reference, to separate sequencing errors from errors already in the DNA."
            ),
            helptext="""
                When both reads of a pair cover the same reference position, riker compares the
                read's base to its mate's base and to the reference:

                * **Read differs from mate and reference** - the mate agrees with the reference, so
                  the error most likely happened during sequencing of this read.
                * **Read and mate agree, differ from reference** - both reads carry the same change,
                  so it was most likely present before sequencing (e.g. a PCR error or DNA damage),
                  or is a real variant not excluded by `--vcf`.
                * **Read, mate and reference all differ** - rare; often low-quality bases.

                Values are percentages of all overlapping bases. Samples with short inserts have more
                overlapping bases and so give more reliable estimates.
            """,
            plot=bargraph.plot(bar_data, cats, pconfig),
        )

    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_error_overlap")
    return set(data_by_sample.keys())
