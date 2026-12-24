import gzip
import logging
import math
import re
from pathlib import Path

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, table
from multiqc.plots.table_object import ColumnDict, ValueT
from multiqc.types import SectionAlert

log = logging.getLogger(__name__)

HEADER = "Threshold True-pos-baseline True-pos-call False-pos False-neg Precision Sensitivity F-measure"
Row = dict[str, ValueT]


def parse_summary(contents: str) -> list[Row]:
    lines = [line.split() for line in contents.splitlines() if line.strip()]
    if not lines or lines[0] != HEADER.split():
        raise ValueError("Invalid vcfeval summary header")
    rows: list[Row] = []
    for fields in lines[1:]:
        if len(fields) == 1 and set(fields[0]) == {"-"}:
            continue
        threshold, baseline, calls, fp, fn, precision, sensitivity, f_measure = fields
        if threshold != "None" and not math.isfinite(float(threshold)):
            raise ValueError("Invalid vcfeval threshold")
        counts = [int(value) for value in (baseline, calls, fp, fn)]
        scores = [float(value) for value in (precision, sensitivity, f_measure)]
        if min(counts) < 0 or not all(0 <= score <= 1 for score in scores):
            raise ValueError("Invalid vcfeval count or score")
        values: list[ValueT] = [threshold, *counts, *scores]
        rows.append(dict(zip(HEADER.split(), values, strict=True)))
    if not rows:
        raise ValueError("Missing vcfeval summary rows")
    return rows


class MultiqcModule(BaseMultiqcModule):
    """
    RTG Tools vcfeval compares variants by the haplotypes they produce. Generate a report with
    `rtg vcfeval -b baseline.vcf.gz -c calls.vcf.gz -t genome.sdf -o sample`.

    MultiQC reads `sample/summary.txt` or `sample.summary.txt`. The table includes every reported
    threshold. General Statistics and variant counts use the unfiltered (`None`) row when available,
    otherwise the first reported threshold. Scores range from 0 to 1.
    """

    def __init__(self) -> None:
        super().__init__(
            name="RTG Tools",
            anchor="rtgtools",
            href="https://github.com/RealTimeGenomics/rtg-tools",
            info="Compares variant calls against a baseline at the haplotype level using vcfeval.",
            doi="10.1101/023754",
            license="BSD 2-Clause License",
            license_url="https://github.com/RealTimeGenomics/rtg-tools/blob/master/LICENSE.txt",
        )
        sources: dict[str, Path] = {}
        summaries: dict[str, list[Row]] = {}
        for f in self.find_log_files("rtgtools/vcfeval"):
            root = Path(f["root"])
            sample = f["s_name"]
            if f["fn"] == "summary.txt":
                directory = root if root.name else root.resolve()
                sample = self.clean_s_name(directory.name, f, root=str(directory.parent))
            if sample in summaries:
                log.debug(f"Duplicate sample name found! Overwriting: {sample}")
            try:
                summaries[sample] = parse_summary(f["f"])
            except ValueError as exc:
                raise ValueError(f"Invalid vcfeval summary {root / f['fn']}: {exc}") from exc
            self.add_data_source(f, s_name=sample, section="vcfeval")
            sources[sample] = root / f["fn"]

        summaries = self.ignore_samples(summaries)
        if not summaries:
            raise ModuleNoSamplesFound
        versions = self._versions({sources[s] for s in summaries})
        for sample in summaries:
            self.add_software_version(versions.get(sources[sample]), sample)
        log.info(f"Found {len(summaries)} vcfeval reports")

        selected = {s: next((r for r in rows if r["Threshold"] == "None"), rows[0]) for s, rows in summaries.items()}
        data = {
            s if row is selected[s] else f"{s} (threshold {row['Threshold']})": row
            for s, rows in summaries.items()
            for row in rows
        }
        metrics: dict[str, ColumnDict] = {
            "Precision": {"title": "Precision", "description": "Fraction of calls that match the baseline"},
            "Sensitivity": {
                "title": "Sensitivity",
                "description": "Recall, the fraction of baseline variants recovered",
            },
            "F-measure": {"title": "F-measure", "description": "F1 score, the harmonic mean of precision and recall"},
        }
        for column in metrics.values():
            column.update({"min": 0, "max": 1, "scale": "RdYlGn", "format": "{:.4f}"})
        self.general_stats_addcols(selected, self.get_general_stats_headers(metrics), namespace="vcfeval")
        self.add_section(
            name="vcfeval Summary",
            anchor="rtgtools-vcfeval-summary",
            description="None includes all calls. Numeric thresholds show results after score filtering.",
            plot=table.plot(
                data,
                {
                    "Threshold": {"title": "Threshold", "scale": False},
                    "True-pos-baseline": {
                        "title": "TP baseline",
                        "description": "Matched baseline variants",
                        "scale": "Greens",
                    },
                    "True-pos-call": {"title": "TP call", "description": "Matched call variants", "scale": "Greens"},
                    "False-pos": {"title": "FP", "description": "Unmatched calls", "scale": "Reds"},
                    "False-neg": {"title": "FN", "description": "Missed baseline variants", "scale": "Oranges"},
                    **metrics,
                },
                pconfig={"id": "rtgtools_vcfeval_summary", "title": "RTG Tools: vcfeval Summary"},
            ),
        )
        self._add_variant_counts(selected)
        self.write_data_file(data, "multiqc_rtgtools_vcfeval")

    def _versions(self, summaries: set[Path]) -> dict[Path, str]:
        versions = {}
        for f in self.find_log_files("rtgtools/version", filecontents=False):
            path = Path(f["root"]) / f["fn"]
            summary = path.with_name(
                re.sub(r"(?:weighted_roc|non_snp_roc|snp_roc)\.tsv\.gz$|vcfeval\.log$", "summary.txt", path.name)
            )
            if summary not in summaries or summary in versions:
                continue
            with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as fh:
                match = re.search(r"RTG Tools (\d[\w.-]*)", fh.read(1024))
                if match:
                    versions[summary] = match[1]
        return versions

    def _add_variant_counts(self, selected: dict[str, Row]) -> None:
        calls = {
            "True-pos-call": {"name": "True positive calls", "color": "#41ab5d"},
            "False-pos": {"name": "False positives", "color": "#de2d26"},
        }
        baseline = {
            "True-pos-baseline": {"name": "True positive baseline", "color": "#41ab5d"},
            "False-neg": {"name": "False negatives", "color": "#fd8d3c"},
        }
        empty = [s for s, row in selected.items() if not any(row[key] for key in (*calls, *baseline))]
        self.add_section(
            name="vcfeval Variant Counts",
            anchor="rtgtools-vcfeval-counts",
            description="Matched variants can have different representations in the calls and baseline. Each view counts records in one set.",
            alerts=[SectionAlert(level="info", message="No variants in either set.", affected_samples=empty)]
            if empty
            else [],
            plot=bargraph.plot(
                [selected, selected],
                [calls, baseline],
                pconfig={
                    "id": "rtgtools_vcfeval_counts",
                    "title": "RTG Tools: vcfeval Variant Counts",
                    "ylab": "Variants",
                    "data_labels": [{"name": "Calls"}, {"name": "Baseline"}],
                    "hide_zero_cats": False,
                },
            )
            if len(empty) < len(selected)
            else None,
        )
