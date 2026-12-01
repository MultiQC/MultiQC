"""Parse riker `error` outputs (error-mismatch.txt, error-indel.txt, error-overlap.txt).

Each file has one row per (stratifier, covariate) combination, e.g. error rate by base
quality ('bq') or by read cycle. The row where both are 'all' holds the overall metrics for
the sample, and is the one reported here.

"""

import logging
from collections.abc import Callable

from multiqc.plots import bargraph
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
    return row.get("stratifier") == "all" and row.get("covariate") == "all"


def _read_overall_rows(
    module,
    search_key: str,
    section: str,
    columns: dict[str, tuple[str, Callable]],
) -> dict[str, dict[str, float | int | None]]:
    """
    Collect the overall (`all / all`) row for each sample from one kind of error file.

    `columns` maps the key stored in MultiQC to (riker column name, parser). The stored key
    can differ from riker's column name: the mismatch and indel files both have a `q_score`
    column, and they share the General Stats namespace, so the indel one is renamed.
    """
    data_by_sample: dict[str, dict[str, float | int | None]] = {}

    for f in module.find_log_files(search_key, filehandles=True):
        for row in read_tsv(f["f"], source=f["fn"]):
            sample = row.get("sample")
            # skip the stratified rows, only the overall row is used for the summary.
            if not sample or not _is_overall_row(row):
                continue
            s_name = module.clean_s_name(sample, f)
            try:
                data_by_sample[s_name] = {key: parse(row[col]) for key, (col, parse) in columns.items()}
            except (KeyError, TypeError, ValueError) as e:
                log.warning(f"riker: skipping row in {f['fn']} for sample {sample}: {e}")
                continue
            module.add_data_source(f, s_name, section=section)

    return module.ignore_samples(data_by_sample)


def _pct(x):
    """riker reports error rates as fractions; MultiQC shows them as percentages."""
    return x * 100 if x is not None else None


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
    return set(data_by_sample.keys())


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


# Overlap disagreement categories: (riker column, label, explanation).
_OVERLAP_CATEGORIES = [
    (
        "bases_mismatching_ref_and_mate",
        "Read differs from mate and reference",
        "likely sequencing error",
    ),
    (
        "bases_matching_mate_but_not_ref",
        "Read and mate agree, differ from reference",
        "likely pre-sequencing error, e.g. PCR or DNA damage",
    ),
    (
        "bases_in_three_way_disagreement",
        "Read, mate and reference all differ",
        "",
    ),
]


def _parse_overlap(module) -> set:
    columns: dict[str, tuple[str, Callable]] = {"overlapping_read_bases": ("overlapping_read_bases", to_int)}
    columns.update({col: (col, to_int) for col, _, _ in _OVERLAP_CATEGORIES})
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
        bar_data[s_name] = {col: 100.0 * (row[col] or 0) / total for col, _, _ in _OVERLAP_CATEGORIES}

    if bar_data:
        cats = {col: {"name": label} for col, label, _ in _OVERLAP_CATEGORIES}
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
