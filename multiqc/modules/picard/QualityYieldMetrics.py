"""MultiQC submodule to parse output from Picard QualityYieldMetrics"""

import logging
from typing import TextIO, cast

from multiqc.base_module import BaseMultiqcModule
from multiqc.modules.picard import util
from multiqc.plots import table
from multiqc.plots.table_object import ColumnDict, TableConfig, ValueT
from multiqc.types import ColumnKey, SampleName

# Initialise the logger
log = logging.getLogger(__name__)

DESC = {
    "TOTAL_READS": "The total number of reads in the input file",
    "PF_READS": "The number of reads that are PF - pass filter",
    "READ_LENGTH": "The average read length of all the reads (will be fixed for a lane)",
    "TOTAL_BASES": "The total number of bases in all reads",
    "PF_BASES": "The total number of bases in all PF reads",
    "Q20_BASES": "The number of bases in all reads that achieve quality score 20 or higher",
    "PF_Q20_BASES": "The number of bases in PF reads that achieve quality score 20 or higher",
    "Q30_BASES": "The number of bases in all reads that achieve quality score 30 or higher",
    "PF_Q30_BASES": "The number of bases in PF reads that achieve quality score 30 or higher",
    "Q20_EQUIVALENT_YIELD": "The sum of quality scores of all bases divided by 20",
    "PF_Q20_EQUIVALENT_YIELD": "The sum of quality scores of all bases in PF reads divided by 20",
}


# Each percentage uses the corresponding population of reads or bases.
PERCENTAGES = {
    "PF_READS": ("TOTAL_READS", "Percentage of reads passing filter"),
    "PF_BASES": ("TOTAL_BASES", "Percentage of bases in reads passing filter"),
    "Q20_BASES": ("TOTAL_BASES", "Percentage of all bases with quality at least Q20"),
    "PF_Q20_BASES": ("PF_BASES", "Percentage of bases in passing reads with quality at least Q20"),
    "Q30_BASES": ("TOTAL_BASES", "Percentage of all bases with quality at least Q30"),
    "PF_Q30_BASES": ("PF_BASES", "Percentage of bases in passing reads with quality at least Q30"),
}


def parse_reports(module: BaseMultiqcModule) -> set[str]:
    """Find Picard QualityYieldMetrics reports and parse their data"""

    # Set up vars
    data_by_sample: dict[str, dict[str, int]] = {}
    expected_header = list(DESC.keys())

    # Go through logs and find Metrics
    for f in module.find_log_files("picard/quality_yield_metrics", filehandles=True):
        # Sample name from input file name by default.
        s_name: str | None = f["s_name"]

        handle = cast(TextIO, f["f"])
        for line in handle:
            maybe_s_name = util.extract_sample_name(
                module,
                line,
                f,
                picard_tool="CollectQualityYieldMetrics",
            )
            if maybe_s_name:
                s_name = maybe_s_name

            if s_name is None:
                continue

            if util.is_line_right_before_table(line, picard_class="QualityYieldMetrics"):
                keys = handle.readline().strip("\n").split("\t")
                if keys != expected_header:
                    continue

                if s_name in data_by_sample:
                    log.debug(f"Duplicate sample name found in {f['fn']}! Overwriting: {s_name}")
                module.add_data_source(f, s_name, section="QualityYieldMetrics")

                values = map(int, handle.readline().strip("\n").split("\t"))
                data_by_sample[s_name] = dict(zip(keys, values, strict=True))
                s_name = None

    data_by_sample = module.ignore_samples(data_by_sample)
    if not data_by_sample:
        return set()

    module.add_software_version(None)

    # Keep the exported Picard fields unchanged. Undefined percentages are left blank.
    report_data: dict[SampleName | str, dict[ColumnKey | str, ValueT]] = {}
    for sample, counts in data_by_sample.items():
        report_data[sample] = {**counts}
        for key, (denominator, _) in PERCENTAGES.items():
            if counts[denominator]:
                report_data[sample][f"PCT_{key}"] = 100 * counts[key] / counts[denominator]

    headers = _get_table_headers()
    visible = {"TOTAL_READS", "PCT_Q30_BASES", "PCT_PF_Q30_BASES"}
    stats_headers: dict[str, ColumnDict] = {
        key: {**header, "hidden": key not in visible} for key, header in headers.items()
    }
    module.general_stats_addcols(report_data, stats_headers, namespace="QualityYieldMetrics")

    module.add_section(
        name="Quality Yield Metrics",
        anchor=f"{module.anchor}-quality-yield-metrics",
        description="Read counts, base quality and Q20 equivalent yield for all reads and reads passing filter (PF).",
        plot=table.plot(
            report_data,
            headers,
            pconfig=TableConfig(
                id=f"{module.anchor}_quality_yield_metrics_table",
                namespace="QualityYieldMetrics",
                title=f"{module.name}: Quality Yield Metrics",
                min=0,
            ),
        ),
    )
    module.write_data_file(data_by_sample, f"multiqc_{module.anchor}_QualityYieldMetrics")
    return set(data_by_sample)


def _get_table_headers() -> dict[str, ColumnDict]:
    headers: dict[str, ColumnDict] = {}
    for key, description in DESC.items():
        title = key.replace("_", " ").title().replace("Pf ", "PF ")
        header: ColumnDict = {"title": title, "description": description, "scale": "Blues"}
        if key == "READ_LENGTH":
            header.update({"suffix": " bp", "format": "{:,.0f}"})
        else:
            # Shared keys apply the configured count multipliers and unit suffixes.
            header["shared_key"] = "read_count" if key.endswith("_READS") else "base_count"
        headers[key] = header
        if key in PERCENTAGES:
            headers[f"PCT_{key}"] = {
                "title": f"% {title}",
                "description": PERCENTAGES[key][1],
                "min": 0,
                "max": 100,
                "suffix": "%",
                "format": "{:,.2f}",
                "scale": "RdYlGn",
            }
    return headers
