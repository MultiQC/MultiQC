"""MultiQC module to parse output from Cell Ranger multi."""

import json
import logging
import re
from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import dataclass, field
from html import escape
from pathlib import Path
from typing import Any, NamedTuple

from multiqc import BaseMultiqcModule
from multiqc.modules.cellranger.utils import SectionData
from multiqc.plots import linegraph, table

log = logging.getLogger(__name__)

# Each modality defines sample and library outputs, respectively.
MODALITIES = {
    "Gene Expression": (
        "gex",
        "GEX",
        ("cell-metrics", "cell-table", "gex_cells"),
        ("library-metrics", "library-table", "gex_libraries"),
    ),
    "VDJ T": (
        "vdj-t",
        "VDJ-T",
        ("annotation-metrics", "annotation-table", "vdj_t_anno"),
        ("expression-metrics", "expression-table", "vdj_t_expr"),
    ),
    "VDJ B": (
        "vdj-b",
        "VDJ-B",
        ("annotation-metrics", "annotation-table", "vdj_b_anno"),
        ("expression-metrics", "expression-table", "vdj_b_expr"),
    ),
    "Antibody Capture": (
        "antibody",
        "Antibody",
        ("expression-mapping-metrics", "expression-mapping-table", "antibody_expr"),
        ("library-metrics", "library-table", "antibody_libraries"),
    ),
    "Multiplexing Capture": (
        "cmo",
        "CMO",
        ("cell-metrics", "cell-table", "cmo_cells"),
        ("library-metrics", "library-table", "cmo_libraries"),
    ),
}
TAB_MODALITIES = {
    "gex_tab": "gex",
    "vdj_t_tab": "vdj-t",
    "vdj_b_tab": "vdj-b",
    "antibody_tab": "antibody",
    "cmo_tab": "cmo",
}
SECTION_ORDER = ("gex", "vdj-t", "vdj-b", "antibody", "cmo", "flex")
ALERT_STATUS = {"INFO": "PASS", "WARN": "WARN", "ERROR": "FAIL"}
PLOT_TYPES = {
    "barcode_rank_plot": ("bcrank", "bcr", "Barcode Rank", "Barcodes", "UMI counts"),
    "median_genes_per_cell_plot": (
        "genes",
        "genes",
        "Median Genes per Cell",
        "Mean reads per cell",
        "Median genes per cell",
    ),
    "sequencing_saturation_plot": (
        "sequencing",
        "sequencing",
        "Sequencing Saturation",
        "Mean reads per cell",
        "Sequencing saturation (%)",
    ),
}
GENERAL_METRICS = {
    ("sample", "total_singlets"): ("cells", "Cells", "cell_count"),
    ("library", "mean_reads_per_cell_associated_partition"): (
        "mean reads/cell",
        "Mean reads per cell (library)",
        "reads_per_cell",
    ),
    ("sample", "median_genes_per_singlet"): ("median genes/cell", "Median genes per cell", None),
    ("library", "sequencing_saturation"): ("sequencing saturation", "Sequencing saturation (library)", None),
}
VISIBLE_METRICS = {
    "cells",
    "cells assigned to a sample",
    "cells with productive v-j spanning pair",
    "fraction antibody reads usable",
    "fraction cmo reads usable",
    "fraction reads in cells",
    "mean reads per cell",
    "median genes per cell",
    "median umi counts per cell",
    "number of reads",
    "sequencing saturation",
    "vdj cells",
}
SECTION_TITLES = {
    ("gex", "cell-metrics"): "Gene-Expression: Cell Metrics",
    ("gex", "library-metrics"): "Gene-Expression: Library Metrics Summary",
    ("vdj-t", "expression-metrics"): "VDJ-T: Expression Metrics",
    ("vdj-t", "annotation-metrics"): "VDJ-T: Annotation Metrics",
    ("vdj-b", "expression-metrics"): "VDJ-B: Expression Metrics",
    ("vdj-b", "annotation-metrics"): "VDJ-B: Annotation Metrics",
    ("antibody", "expression-mapping-metrics"): "Antibody: Expression and Mapping Metrics",
}
SECTION_DESCRIPTIONS = {
    "gex-alerts": "Gene Expression alerts reported at the library or sample level.",
    "gex-cell-metrics": "Sample-level Gene Expression cell and read metrics.",
    "gex-library-metrics": "Library-level Gene Expression sequencing and QC metrics.",
    "gex-sample-bcrank-section": "Gene Expression UMI counts by barcode rank for each sample.",
    "gex-sample-genes-section": "Median genes per cell by mean reads per cell at the sample level.",
    "gex-bcrank-section": "Gene Expression UMI counts by barcode rank at the library level.",
    "gex-genes-section": "Median genes per cell by mean reads per cell at the library level.",
    "gex-sequencing-section": "Gene Expression library saturation by mean reads per cell.",
    "vdj-t-alerts": "Alerts grouped by the level reported by Cell Ranger.",
    "vdj-t-annotation-metrics": "Sample-level VDJ-T cell and annotation metrics.",
    "vdj-t-expression-metrics": "Library-level VDJ-T sequencing, mapping, and cell metrics.",
    "vdj-b-alerts": "Alerts grouped by the level reported by Cell Ranger.",
    "vdj-b-annotation-metrics": "Sample-level VDJ-B cell and annotation metrics.",
    "vdj-b-expression-metrics": "Library-level VDJ-B sequencing, mapping, and cell metrics.",
    "antibody-alerts": "Alerts grouped by the level reported by Cell Ranger.",
    "antibody-expression-mapping-metrics": "Sample-level Antibody Capture cell, read, and UMI metrics.",
    "antibody-library-metrics": "Library-level Antibody Capture sequencing and QC metrics.",
    "antibody-bcrank-section": "Antibody Capture UMI counts by barcode rank at the library level.",
    "antibody-sequencing-section": "Antibody Capture library saturation by mean reads per cell.",
    "cmo-alerts": "CMO alerts reported for the multiplexing library.",
    "cmo-library-metrics": "Library-level sequencing and multiplexing metrics for CMO capture.",
    "cmo-assignment-metrics": "Library-level assignment and QC metrics by CMO tag.",
    "cmo-bcrank-section": "CMO library UMI counts by barcode rank.",
    "flex-library-metrics": "Library-level cell and UMI counts and percentages by Flex probe barcode, with associated sample IDs.",
    "parameters": "Selected run settings and library parameters for each sample.",
}
# Higher values are better for all metrics in this list. _threshold_formatting highlights low values,
# so a metric where lower is better needs its own comparison before it can be added here.
THRESHOLD_METRICS = {
    ("gex", "sample", "total_singlets"),
    ("gex", "library", "cell_associated_partitions"),
    ("gex", "sample", "confidently_mapped_reads_in_cells"),
    ("gex", "library", "reads_in_cell_associated_partitions"),
    ("antibody", "sample", "total_singlets"),
    ("antibody", "library", "cell_associated_partitions"),
    ("antibody", "library", "fraction_antibody_reads_usable"),
    ("vdj-t", "library", "vdj_filtered_bcs"),
    ("vdj-b", "library", "vdj_filtered_bcs"),
}
NEUTRAL_SCALES = ("Blues", "Purples")
PARAMETERS = {
    "Chemistry",
    "Transcriptome",
    "Include Introns",
    "Probe Set Name",
    "Number of Genes Targeted",
    "V(D)J Reference",
}
DESIGN_FIELDS = {
    "multiplexing_method": "Multiplexing method",
    "is_rtl": "RTL",
    "is_barnyard": "Barnyard",
    "include_introns": "Include introns",
}


def _extract_web_summary_data(html: str, path: Path) -> dict[str, Any]:
    assignments = list(re.finditer(r"^[ \t]*const[ \t]+data[ \t]*=\s*", html, re.MULTILINE))
    if not assignments:
        raise ValueError(f"{path}: Missing const data assignment")
    if len(assignments) > 1:
        raise ValueError(f"{path}: Ambiguous web summary: multiple const data assignments")

    # The JSON can span multiple lines and is followed by the rest of the HTML.
    try:
        data, end = json.JSONDecoder().raw_decode(html, assignments[0].end())
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path}: Invalid or truncated JSON in const data: {exc}") from exc

    if not isinstance(data, dict):
        raise ValueError(f"{path}: Expected a JSON object in const data")  # noqa: TRY004 - Invalid file contents
    if not re.match(r"\s*;?\s*</script\s*>", html[end:], re.IGNORECASE):
        raise ValueError(f"{path}: Expected a closing </script> after const data JSON")

    return data


def _metric_values(metric: dict[str, Any]):
    value = metric["value"]
    kind = metric["config"]["type"]
    percent = {"suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}"}
    if kind == "CountAndPercent":
        yield "count", " (count)", value["numerator"] if value is not None else None, {"format": "{:,.0f}"}
        fraction = (
            100 * value["numerator"] / value["denominator"] if value is not None and value["denominator"] else None
        )
        yield "percent", " (%)", fraction, percent
    elif kind == "Percent":
        yield "value", "", value * 100 if value is not None else None, percent
    else:
        yield (
            "value",
            "",
            value,
            {"format": "{:,.0f}"} if kind in {"FloatAsInt", "usize"} else {},
        )


def _threshold_formatting(config, metric_key):
    rules = defaultdict(list)
    multiplier = 100 if config["type"] == "Percent" else 1
    for alert in config["alerts"]:
        if alert["if_metric_is"] is not None or any(value is not None for value in alert["conditions"].values()):
            continue
        for severity in ("warn", "error"):
            threshold = alert[f"{severity}_threshold"]
            if threshold is not None:
                # The selected 10.1 alerts set if_metric_is to null. Choose comparisons to match
                # the alert text without parsing it: "Ideal > 70%" warns at <= 70%, while VDJ's
                # "Ideal >= 10" warns at < 10.
                comparator = "le"
                if severity == "error":
                    comparator = "eq" if threshold == 0 else "lt"
                elif metric_key == "vdj_filtered_bcs":
                    comparator = "lt"
                rules[f"cellranger_multi_{severity}"].append({comparator: threshold * multiplier})
    if not rules:
        return {}
    return {
        "scale": False,
        "cond_formatting_rules": dict(rules),
        "cond_formatting_colours": [{"cellranger_multi_warn": "#9a5700"}, {"cellranger_multi_error": "#b42318"}],
    }


def _consistent_threshold_formatting(formatting, previous):
    if previous is not None and previous.get("cond_formatting_rules") != formatting.get("cond_formatting_rules"):
        return {}
    return formatting


def _assign_neutral_scales(headers):
    index = 0
    for header in headers.values():
        if "scale" in header:
            continue
        header["scale"] = NEUTRAL_SCALES[index % len(NEUTRAL_SCALES)]
        if not header.get("hidden"):
            index += 1


class _MetricIdentity(NamedTuple):
    category: str
    group_header: str | None
    group: str | None
    metric_key: str
    title: str
    occurrence: int
    part: str


@dataclass
class _MetricSection:
    data: dict[str, dict[_MetricIdentity, Any]] = field(default_factory=dict)
    headers: dict[_MetricIdentity, dict] = field(default_factory=dict)


def _metric_column_keys(identities: Iterable[_MetricIdentity], table_id: str) -> dict[_MetricIdentity, str]:
    def slugify(value: str) -> str:
        return re.sub(r"[^a-z0-9]+", "-", value.lower()).strip("-")

    group_types = {
        "Physical library ID": "physical-library",
        "Fastq ID": "fastq",
        "Probe barcode ID": "probe",
        "CMO Name": "cmo",
    }
    # Keys use title[__part][__group-type__group][__occ-N]. Append __metric-KEY
    # to every column sharing a base key, after considering the whole table.
    bases = {}
    for identity in identities:
        fields = [slugify(identity.title) or "metric"]
        if identity.part != "value":
            fields.append(identity.part)
        if identity.group_header is not None or identity.group is not None:
            group_header = identity.group_header or "group"
            fields.append(group_types.get(group_header, slugify(group_header)))
        if identity.group is not None:
            fields.append(slugify(identity.group))
        if identity.occurrence != 1:
            fields.append(f"occ-{identity.occurrence}")
        bases[identity] = "__".join(fields)

    counts = Counter(bases.values())
    keys = {}
    owners: dict[str, _MetricIdentity] = {}
    for identity, base in bases.items():
        key = f"{base}__metric-{slugify(identity.metric_key)}" if counts[base] > 1 else base
        if key in owners:
            raise ValueError(
                f"Cell Ranger multi column key collision in table {table_id!r}: "
                f"{key!r} maps to both {owners[key]!r} and {identity!r}"
            )
        owners[key] = identity
        keys[identity] = key
    return keys


def _collect_metrics(metrics, level, sample, tables, general):
    seen: dict[tuple, list] = defaultdict(list)
    for metric in metrics:
        title = metric["config"]["header"]
        if title == "Paired clonotype diversity":
            continue
        modality = metric["library_type"]
        slug, label, sample_output, library_output = MODALITIES[modality]
        output = library_output if level == "library" else sample_output
        group = metric.get("grouping_key")
        group_header = metric.get("grouping_header")
        if group_header == "Probe barcode ID":
            slug, label = "flex", "Flex Probe Barcodes"
            output = (f"{level}-metrics", f"{level}-table", f"flex_{level}")
        elif modality == "Multiplexing Capture" and group_header == "CMO Name":
            output = ("assignment-metrics", "assignment-table", "cmo_assignments")
        anchor, table_id, export = output
        namespace = f"Multi-{label}"
        section_title = SECTION_TITLES.get((slug, anchor), f"{label}: {level.title()} Metrics")
        if anchor == "assignment-metrics":
            section_title = "CMO: Assignment Metrics"
        if slug == "flex":
            section_title = f"Flex: {level.title()} Probe Barcode Metrics"
        section = tables[(slug, anchor, table_id, export, section_title, namespace)]
        metric_key = metric["key"]
        identity = (metric["category"], group_header, group, metric_key, title)
        # Some source cards repeat the same identifier; retain differing values without overwriting.
        values = seen[(modality, *identity)]
        if metric["value"] in values:
            continue
        values.append(metric["value"])
        preferred = GENERAL_METRICS.get((level, metric_key)) if modality == "Gene Expression" else None
        if (slug, level, metric_key) in THRESHOLD_METRICS:
            metric_formatting = _threshold_formatting(metric["config"], metric_key)
        else:
            metric_formatting = {"scale": False} if metric["config"]["type"] == "String" else {}
        for part, suffix, value, formatting in _metric_values(metric):
            column = _MetricIdentity(*identity, len(values), part)
            group_label = f" ({group_header}: {group})" if group is not None else ""
            title_group_label = (
                f" ({group})"
                if group is not None and title == group_header and group_header in {"Probe barcode ID", "CMO Name"}
                else group_label
            )
            disambiguator = f" [{len(values)}]" if len(values) > 1 else ""
            header = {
                "title": f"{title}{suffix}{title_group_label}{disambiguator}",
                "description": f"{level.title()} / {modality} / {metric['category']}{group_label}",
                "hidden": title.lower() not in VISIBLE_METRICS and group_header not in {"Probe barcode ID", "CMO Name"},
                **formatting,
                **_consistent_threshold_formatting(metric_formatting, section.headers.get(column)),
            }
            row = section.data.setdefault(sample, {})
            if value is not None:
                row[column] = value
            section.headers[column] = header
            if (
                preferred is not None
                and part == "value"
                and (level == "sample" or group_header == "Physical library ID")
            ):
                key, heading, shared = preferred
                general.headers[key] = {
                    "title": heading,
                    "description": f"Gene Expression {level} metric",
                    "namespace": "Multi-Gex",
                    **({"shared_key": shared} if shared else {}),
                    **formatting,
                    **_consistent_threshold_formatting(metric_formatting, general.headers.get(key)),
                }
                if value is not None:
                    general.data[sample].setdefault(key, value)


def _merge_barcode_traces(traces):
    # Ignore nonpositive points on log axes, including the isolated origin markers.
    segments = []
    for trace in traces:
        points = sorted(
            {
                (x, y)
                for x, y in zip(trace["x"], trace["y"], strict=True)
                if x is not None and y is not None and x > 0 and y > 0
            }
        )
        if points:
            segments.append(points)
    chains: list[list] = []
    for points in sorted(segments):
        # A shared endpoint is evidence of continuity; never bridge a gap.
        if chains and chains[-1][-1] == points[0]:
            chains[-1].extend(points[1:])
        else:
            chains.append(points)
    series = []
    for points in chains:
        # Preserve conflicting y values at the same rank in separate series.
        occurrences = defaultdict(int)
        by_occurrence: list[dict] = []
        for x, y in points:
            occurrence = occurrences[x]
            if occurrence == len(by_occurrence):
                by_occurrence.append({})
            by_occurrence[occurrence][x] = y
            occurrences[x] += 1
        series.extend(by_occurrence)
    return series


def _html_table_headers(headers):
    # MultiQC's table exporter uses visible titles as keys. Keep titles unique within
    # each table so columns with the same title cannot overwrite each other in the export.
    titles = {key: header["title"] for key, header in headers.items()}
    while True:
        counts = Counter(titles.values())
        if all(count == 1 for count in counts.values()):
            break
        titles = {key: f"{title} [{key}]" if counts[title] > 1 else title for key, title in titles.items()}

    # MultiQC interpolates these into HTML; the Bootstrap tooltip displays the description as text.
    return {
        key: {
            **header,
            "title": escape(titles[key]),
            "description": escape(header["description"]),
        }
        for key, header in headers.items()
    }


def _format_parameter_value(value: str | bool) -> str:
    text = str(value)
    normalized = text.lower()
    if normalized in {"true", "yes"}:
        return "Enabled"
    if normalized in {"false", "no"}:
        return "Disabled"
    return text


def _collect_tab_data(tabs, level, sample, alerts, plots, plot_help, parameters):
    for tab_key, slug in TAB_MODALITIES.items():
        tab = tabs.get(tab_key)
        if tab is None:
            continue
        section = alerts[slug]
        for alert in tab["alerts"]:
            title = f"{level.title()}: {alert['title']}"
            status = ALERT_STATUS[alert["level"]]
            columns = section.data.setdefault(sample, {})
            if title not in columns or ("PASS", "WARN", "FAIL").index(status) > ("PASS", "WARN", "FAIL").index(
                columns[title]
            ):
                columns[title] = status
            # Keep distinct explanations if the same alert has different messages across reports.
            section.headers.setdefault(title, {"title": title, "messages": {}})["messages"].setdefault(
                alert["message"], None
            )
        content = tab["content"]
        parameter_table = content.get("parameters_table")
        if parameter_table is not None:
            for name, value in parameter_table["rows"]:
                if name in PARAMETERS and isinstance(value, str) and not re.search(r"[/\\]|^~", value):
                    key = f"{slug}_{level}_{name}"
                    parameters.update_sample(
                        {key: _format_parameter_value(value)},
                        {key: {"title": f"{slug.upper()} {level}: {name}"}},
                        sample,
                    )
        for plot_key in PLOT_TYPES:
            card = content.get(plot_key)
            plot = card["plot"] if card is not None else None
            if plot is None:
                continue
            help_info = card.get("help")
            if help_info and (help_text := help_info.get("helpText")):
                plot_help[slug, level, plot_key][sample] = help_text
            if plot_key == "barcode_rank_plot":
                curves = _merge_barcode_traces(plot["data"])
                for index, points in enumerate(curves, 1):
                    name = f"Segment {index}" if len(curves) > 1 else ""
                    plots[slug, level, plot_key][sample][name] = points
                continue
            for index, trace in enumerate(plot["data"], 1):
                points_by_occurrence: list[dict] = [{}]
                occurrences: dict = defaultdict(int)
                for x_value, y_value in zip(trace["x"], trace["y"], strict=True):
                    if x_value is None or y_value is None:
                        continue
                    occurrence = occurrences[x_value]
                    if occurrence == len(points_by_occurrence):
                        points_by_occurrence.append({})
                    points_by_occurrence[occurrence][x_value] = (
                        100 * y_value if plot_key == "sequencing_saturation_plot" else y_value
                    )
                    occurrences[x_value] += 1
                name = str(trace.get("name") or "Trace")
                for occurrence, points in enumerate(points_by_occurrence, 1):
                    if points:
                        series = f"{name} {index}" + (f".{occurrence}" if occurrence > 1 else "")
                        plots[slug, level, plot_key][sample][series] = points


def parse_multi_html(module: BaseMultiqcModule):
    """Parse QC from Cell Ranger multi 10.1.x web summaries."""
    general = SectionData()
    parameters = SectionData()
    tables: dict[tuple, _MetricSection] = defaultdict(_MetricSection)
    alerts: dict[str, SectionData] = defaultdict(SectionData)
    plots: dict[tuple, dict] = defaultdict(lambda: defaultdict(dict))
    plot_help: dict[tuple[str, str, str], dict[str, str]] = defaultdict(dict)
    sample_sources: dict[str, Path] = {}

    for file in module.find_log_files("cellranger/multi_html"):
        path = Path(file["root"]) / file["fn"]
        data = _extract_web_summary_data(file["f"], path)

        if "pipeline_version" not in data:
            # Read the legacy version only to explain why an unsupported report was skipped.
            try:
                legacy_version = data["data"]["sample_websummary"]["header_info"]["Pipeline Version"]
            except (KeyError, TypeError):
                legacy_version = None
            log.warning(
                f"{path}: Unsupported legacy Cell Ranger multi format (version: {legacy_version or 'unknown'}); only 10.1.x is supported"
            )
            continue

        crm_version = data["pipeline_version"]
        if not isinstance(crm_version, str) or not re.fullmatch(r"10\.1\.\d+", crm_version):
            log.warning(f"{path}: Unsupported Cell Ranger multi version {crm_version!r}; only 10.1.x is supported")
            continue

        try:
            library = data["library"]
            library_data = library["data"]
            per_sample = data["per_sample"]
            experimental_design = data["experimental_design"]
            if not isinstance(library_data, dict):
                raise ValueError("Expected a JSON object at library.data")  # noqa: TRY004 - Invalid file contents
            if not isinstance(per_sample, list):
                raise ValueError("Expected a JSON array at per_sample")  # noqa: TRY004 - Invalid file contents
            if not isinstance(experimental_design, dict):
                raise ValueError("Expected a JSON object at experimental_design")  # noqa: TRY004 - Invalid file contents
            for entry in per_sample:
                sample_data = entry["data"]
                sample = module.clean_s_name(sample_data["id"], file)
                if sample in sample_sources:
                    log.warning(
                        f"Duplicate sample name {sample!r} in Cell Ranger multi reports: "
                        f"keeping {sample_sources[sample]}, skipping {path}",
                    )
                    continue
                sample_sources[sample] = path
                module.add_software_version(crm_version, sample)
                module.add_data_source(file, sample, module="cellranger", section="multi")
                general.data[sample] = {}
                _collect_metrics(entry["metrics"], "sample", sample, tables, general)
                # Library QC applies to every sample from this web summary.
                _collect_metrics(library["metrics"], "library", sample, tables, general)
                _collect_tab_data(sample_data, "sample", sample, alerts, plots, plot_help, parameters)
                _collect_tab_data(library_data, "library", sample, alerts, plots, plot_help, parameters)
                for key, title in DESIGN_FIELDS.items():
                    value = experimental_design[key]
                    if isinstance(value, bool) or value in ("RTL", "CMO", "OCM"):
                        parameters.update_sample({key: _format_parameter_value(value)}, {key: {"title": title}}, sample)
        except (KeyError, TypeError, ValueError, AttributeError) as exc:
            raise ValueError(f"{path}: Invalid Cell Ranger multi structure: {exc}") from exc

    general.data = module.ignore_samples(general.data)
    if not general.data:
        return 0
    general.headers = {key: general.headers[key] for key, _, _ in GENERAL_METRICS.values() if key in general.headers}
    _assign_neutral_scales(general.headers)
    module.general_stats_addcols(general.data, general.headers)

    sections: dict[tuple[int, int], list] = defaultdict(list)
    for slug, label, _, _ in MODALITIES.values():
        section = alerts[slug]
        rows = {sample: values for sample, values in section.data.items() if sample in general.data}
        if rows:
            title = f"{'Gene-Expression' if slug == 'gex' else label}: Alerts"
            sections[SECTION_ORDER.index(slug), 0].append(
                {
                    "name": title,
                    "anchor": f"cellranger-multi-{slug}-alerts",
                    "helptext": "Hover over an alert column heading to read the message reported by Cell Ranger.",
                    "plot": table.plot(
                        rows,
                        _html_table_headers(
                            {
                                key: {
                                    "title": header["title"],
                                    "description": " | ".join(header["messages"]),
                                    "scale": False,
                                }
                                for key, header in section.headers.items()
                            }
                        ),
                        {"id": f"cellranger-multi-{slug}-alerts-table", "title": f"Cell Ranger multi: {title}"},
                    ),
                }
            )

    exports = {}
    for (slug, anchor, table_id, export, title, namespace), section in tables.items():
        sample_rows = {sample: values for sample, values in section.data.items() if sample in general.data}
        if sample_rows:
            plot_id = f"cellranger-multi-{slug}-{table_id}"
            keys = _metric_column_keys(section.headers, plot_id)
            groups = {
                identity.group
                for identity in section.headers
                if identity.group_header == "Physical library ID"
                and any(identity in row for row in sample_rows.values())
            }
            if len(groups) == 1:
                suffix = f" (Physical library ID: {next(iter(groups))})"
                for identity, header in section.headers.items():
                    if identity.group_header == "Physical library ID":
                        for field in ("title", "description"):
                            header[field] = header[field].replace(suffix, "")
            headers = {keys[identity]: header for identity, header in section.headers.items()}
            rows = {
                sample: {keys[identity]: value for identity, value in row.items()}
                for sample, row in sample_rows.items()
            }
            _assign_neutral_scales(headers)
            sections[SECTION_ORDER.index(slug), 1].append(
                {
                    "name": title,
                    "anchor": f"cellranger-multi-{slug}-{anchor}",
                    "plot": table.plot(
                        rows,
                        _html_table_headers(headers),
                        {
                            "id": plot_id,
                            "title": f"Cell Ranger multi: {title}",
                            "namespace": namespace,
                        },
                    ),
                }
            )
            exports[export] = rows

    labels = {slug: label for slug, label, _, _ in MODALITIES.values()}
    for (slug, level, plot_key), samples in plots.items():
        series = {
            (f"{sample}: {name}" if name else sample): points
            for sample, traces in samples.items()
            if sample in general.data
            for name, points in traces.items()
        }
        if not series:
            continue
        section_id, plot_id, label, xlab, ylab = PLOT_TYPES[plot_key]
        modality_label = "Gene-Expression" if slug == "gex" else labels[slug]
        title = f"{modality_label}: {level.title()} {label}"
        if level == "library" and (
            slug == "gex" or (slug in {"vdj-t", "vdj-b", "antibody"} and section_id == "bcrank")
        ):
            plot_label = "Barcode Rank Plot" if section_id == "bcrank" else label
            title = f"{modality_label}: {plot_label}"
        prefix = f"cellranger-multi-{slug}" + ("-sample" if level == "sample" else "")
        log_axes = plot_key == "barcode_rank_plot"
        help_entries = [
            (sample, text)
            for sample, text in plot_help[slug, level, plot_key].items()
            if sample in general.data and sample in samples
        ]
        helptext = ""
        if help_entries:
            first_sample, helptext = help_entries[0]
            if any(text != helptext for _, text in help_entries[1:]):
                log.warning(f"{title}: Plot help differs between samples; using the text from {first_sample}")
        sections[SECTION_ORDER.index(slug), 2].append(
            {
                "name": title,
                "anchor": f"{prefix}-{section_id}-section",
                "helptext": escape(helptext),
                "autoformat_type": "html",
                "plot": linegraph.plot(
                    series,
                    {
                        "id": f"{prefix}-{plot_id}-plot",
                        "title": f"Cell Ranger multi: {title}",
                        "xlab": xlab,
                        "ylab": ylab,
                        "xlog": log_axes,
                        "ylog": log_axes,
                    },
                ),
            }
        )

    for order in sorted(sections):
        for section in sections[order]:
            description = SECTION_DESCRIPTIONS.get(section["anchor"].removeprefix("cellranger-multi-"))
            module.add_section(**section, description=description)

    parameter_rows = {sample: values for sample, values in parameters.data.items() if sample in general.data}
    if parameter_rows:
        module.add_section(
            name="Parameters: Run Settings",
            anchor="cellranger-multi-parameters",
            description=SECTION_DESCRIPTIONS["parameters"],
            plot=table.plot(
                parameter_rows,
                parameters.headers,
                {
                    "id": "cellranger-multi-parameters-table",
                    "title": "Cell Ranger multi: Run Parameters",
                    "scale": False,
                },
            ),
        )
    for export, rows in exports.items():
        module.write_data_file(rows, f"multiqc_cellranger_{export}")
    return len(general.data)
