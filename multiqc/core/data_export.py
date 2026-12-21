"""
Version 2 of the JSON data export, multiqc.jsonl.gz: JSON Lines with one typed record
per line. The JSON Schema in multiqc/schemas/multiqc-json-v2.json describes one line.

Record order: header, module, software_versions, data_sources, table, table_rows, plot,
plot_data, raw, plugin records (x-<plugin>-<name>), end. Every line starts with {"type":"<type>","id":"<id>"},
so a reader can skip records without parsing them.

iter_records() makes the record stream once; export() sends it to every exporter in
config.data_export_formats (entry points in multiqc.data_exporters.v1). Loaders, in
multiqc.data_loaders.v1, turn a file back into records.
"""

import gzip
import itertools
import json
import logging
import math
from collections.abc import Callable, Iterable, Iterator, Mapping
from datetime import timezone
from importlib.metadata import entry_points
from pathlib import Path
from typing import Annotated, Any, Literal, cast

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, TypeAdapter

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule
from multiqc.core import plugin_hooks
from multiqc.plots.bargraph import BarPlotInputData
from multiqc.plots.box import BoxPlotInputData
from multiqc.plots.heatmap import HeatmapNormalizedInputData
from multiqc.plots.linegraph import LinePlotNormalizedInputData
from multiqc.plots.scatter import ScatterNormalizedInputData
from multiqc.plots.table_object import Cell, ColumnMeta, DataTable, ValueT, _process_and_format_value
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import Anchor, ColumnKey, PlotType, SectionKey, SoftwareVersionMetadata

log = logging.getLogger(__name__)

SCHEMA_VERSION: Literal[2] = 2
CHUNK_SIZE = 1000  # samples (or raw rows) per data record, so that no line grows with the number of samples
GENERAL_STATS_ANCHOR = Anchor("general_stats_table")
CUSTOM_CONTENT_ANCHOR = Anchor("custom_content")

Block = Literal["report", "tables", "plots", "raw"]
RawShape = Literal["sample_scalar", "sample_nested", "rows", "other"]
PlotTypeName = Literal["bar plot", "x/y line", "box plot", "heatmap", "scatter plot"]
PlotInputs = (
    BarPlotInputData
    | LinePlotNormalizedInputData
    | BoxPlotInputData
    | HeatmapNormalizedInputData
    | ScatterNormalizedInputData
)
PLOT_DATA_FIELDS = {
    PlotType.BAR: "data",
    PlotType.LINE: "data",
    PlotType.BOX: "list_of_data_by_sample",
    PlotType.HEATMAP: "rows",
    PlotType.SCATTER: "datasets",
}
DType = Literal["int", "float", "str", "bool", "mixed"]
_DTYPES: dict[type, DType] = {bool: "bool", int: "int", float: "float", str: "str"}


class External(BaseModel):
    """
    Identifies the run of whatever launched MultiQC, such as a pipeline. Other keys are kept as given
    """

    model_config = ConfigDict(extra="allow", coerce_numbers_to_str=True)

    run_id: str | None = None
    run_name: str | None = None
    pipeline: str | None = None


class SourceRun(BaseModel):
    id: str
    external: External | None = None


class Run(BaseModel):
    id: str
    created_at: str = Field(description="ISO 8601, UTC")
    multiqc_version: str
    title: str | None = None
    subtitle: str | None = None
    comment: str | None = None
    header_info: list[dict[str, str]] = []
    command: str
    merged_from: list[SourceRun] | None = Field(
        None, description="Runs loaded into this one, and the runs those were merged from"
    )
    external: External | None = None


class HeaderRecord(BaseModel):
    type: Literal["header"] = "header"
    id: str = Field(description="Run ID")
    schema_version: Literal[2] = SCHEMA_VERSION
    run: Run
    includes: list[Block] = Field(description="Blocks written to this file")


class ModuleRecord(BaseModel):
    type: Literal["module"] = "module"
    id: str = Field(description="Module anchor, unique within the run. Other records refer to modules by it")
    module_id: str = Field(description="Not unique when a module runs more than once")
    name: str
    origin: str | None = Field(None, description="Python distribution that provided the module")
    custom_content: bool
    versions: dict[str, list[str]]
    info: str | None = None
    intro: str | None = None
    comment: str | None = None
    sections: list[dict[str, Any]] | None = None


class SoftwareVersionsRecord(BaseModel):
    type: Literal["software_versions"] = "software_versions"
    id: str = Field(description="Run ID")
    versions: dict[str, dict[str, list[str]]] = Field(description="Group, then software name, then versions")
    metadata: dict[str, dict[str, SoftwareVersionMetadata]] | None = Field(
        None, description="Group, then software name, then its license and DOIs, where modules give them"
    )


class DataSourcesRecord(BaseModel):
    type: Literal["data_sources"] = "data_sources"
    id: str = Field(description="Module anchor")
    key: str | None = Field(None, description="Key the module filed these sources under, if not its name")
    sources: dict[str, dict[str, str]] = Field(description="Section, then sample, then the file it was read from")


class Column(BaseModel):
    """
    Column definition. Holds the table column config as well as the fields below.
    """

    model_config = ConfigDict(extra="allow")

    title: str
    description: str
    namespace: str
    hidden: bool
    dtype: DType | None = Field(None, description="Type of the values. Absent when the column has none")
    modified: bool = Field(description="The report shows values that differ from the raw values")


class TableSection(BaseModel):
    module: str | None = Field(None, description="Module anchor. Set for general stats sections only")
    columns: dict[str, Column]
    column_order: list[str]


class TableRecord(BaseModel):
    type: Literal["table"] = "table"
    id: str = Field(description="Table anchor")
    module: str | None = Field(None, description="Module anchor. Absent for general stats")
    show_table_by_default: bool
    pconfig: dict[str, Any]
    sections: dict[str, TableSection]


class Display(BaseModel):
    mod: ValueT | None = None
    fmt: str


class TableRow(BaseModel):
    sample: str
    values: list[ValueT | None] = Field(description="Raw values, in column_order. NaN is null")
    group: str | None = Field(None, description="Sample group, if not the sample")
    display: dict[str, Display] | None = Field(
        None,
        description=(
            "Column, then the value and text the report shows, where the column definition can't reproduce them "
            "from the raw value (a modify or format function was applied, or the raw value is NaN or infinite)"
        ),
    )


class TableRowsRecord(BaseModel):
    type: Literal["table_rows"] = "table_rows"
    id: str = Field(description="Table anchor")
    section: str
    rows: list[TableRow] = Field(description="In report order. A sample can have more than one row")


class PlotRecord(BaseModel):
    type: Literal["plot"] = "plot"
    id: str = Field(description="Plot anchor")
    plot_type: PlotTypeName
    module: str = Field(description="Module anchor")
    pconfig: dict[str, Any]
    cats: list[dict[str, dict[str, Any]]] | None = Field(None, description="Bar plot: categories of each dataset")
    xcats: list[str | int] | None = Field(None, description="Heatmap: column names")


class PlotDataRecord(BaseModel):
    model_config = ConfigDict(ser_json_inf_nan="strings")

    type: Literal["plot_data"] = "plot_data"
    id: str = Field(description="Plot anchor")
    dataset: int = Field(description="Index of the dataset. Always 0 for heatmaps")
    data: dict[str, Any] | list[Any] = Field(
        description=(
            "Samples of this chunk, as the plot input holds them. Bar plot: sample, then category, then value. "
            "Line plot: list of series, without the fields that have their default value. Box plot: sample, then "
            "values or statistics. Scatter plot: point name, then a point or a list of points. Heatmap: rows of "
            'values. Numbers that are NaN or infinite are the strings "NaN", "Infinity" and "-Infinity"; missing '
            "values are null"
        )
    )
    group_labels: list[str] | None = Field(None, description="Bar plot: group label of each sample in data, in order")
    offset_groups: dict[str, str] | None = Field(None, description="Bar plot: offset group of each sample in data")
    ycats: list[str | int] | None = Field(None, description="Heatmap: name of each row in data")


class RawRecord(BaseModel):
    type: Literal["raw"] = "raw"
    id: str = Field(description="Module anchor")
    section: str = Field(description="Unique within the module")
    shape: RawShape = Field(
        description=(
            "sample_scalar: sample, then key, then a scalar. sample_nested: sample, then key, then anything. "
            "rows: a list of dicts or lists. other: anything else"
        )
    )
    source_key: str = Field(description="Data file name, and key in report_saved_raw_data of multiqc_data.json")
    data: Any = Field(
        None,
        description=(
            "As the module wrote it, with NaN and infinities as null. Records of the sample_ shapes hold up to "
            f"{CHUNK_SIZE} samples, rows records up to {CHUNK_SIZE} rows"
        ),
    )


class EndRecord(BaseModel):
    type: Literal["end"] = "end"
    id: str = Field(description="Run ID")
    records: int = Field(description="Number of lines before this one")


class CustomRecord(BaseModel):
    """
    A plugin's own record. MultiQC doesn't use it, but carries it through a merge unchanged
    """

    model_config = ConfigDict(extra="allow")

    type: str = Field(pattern=r"^x-[a-z0-9_]+-[a-z0-9_-]+$", description="x-<plugin>-<name>")
    id: str


Record = Annotated[
    Annotated[
        HeaderRecord
        | ModuleRecord
        | SoftwareVersionsRecord
        | DataSourcesRecord
        | TableRecord
        | TableRowsRecord
        | PlotRecord
        | PlotDataRecord
        | RawRecord
        | EndRecord,
        Field(discriminator="type"),
    ]
    | CustomRecord,
    Field(union_mode="left_to_right"),
]
record_adapter: TypeAdapter[Record] = TypeAdapter(Record)
Exporter = Callable[[Iterable[Record], Path], Path | None]
RecordFilter = Callable[[Record], Record | Iterable[Record] | None]


def json_schema() -> dict[str, Any]:
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "MultiQC data export, one line of multiqc.jsonl",
        **record_adapter.json_schema(),
    }


def iter_records(data_dir: Path, chunk_size: int = CHUNK_SIZE) -> Iterator[Record]:
    """
    The stream that exporters get: the report's records through report.data_export_filters, then the end
    record counting them
    """
    n = 0
    written: set[tuple[str, str]] = set()
    # Lazy, so it sees the plugin records that the filters wrote before it
    loaded = (r for r in report.loaded_custom_records if (r.type, r.id) not in written)
    for record in itertools.chain(_report_records(data_dir, chunk_size), loaded):
        for out in _filter(record, report.data_export_filters):
            if isinstance(out, HeaderRecord) != (n == 0):
                raise ValueError("data_export_filters must leave the header record first, and only there")
            if isinstance(out, CustomRecord):
                written.add((out.type, out.id))
            n += 1
            yield out
    yield EndRecord(id=report.report_uuid, records=n)


def _filter(record: Record, filters: list[RecordFilter]) -> Iterator[Record]:
    if not filters:
        yield record
        return
    result = filters[0](record)
    if isinstance(result, BaseModel):
        result = [result]
    for out in result or ():
        yield from _filter(out, filters[1:])


def _report_records(data_dir: Path, chunk_size: int) -> Iterator[Record]:
    """
    Raw data of this run is read from the JSON files that write_data_file() left in data_dir
    """
    includes: list[Block] = [
        b
        for b in ("report", "tables", "plots", "raw")
        if b in config.data_json_include and (b != "raw" or config.data_dump_file_write_raw)
    ]
    yield HeaderRecord(id=report.report_uuid, run=_run(), includes=includes)

    visible = [mod for mod in report.modules if not mod.hidden]
    hidden = {mod.anchor for mod in report.modules if mod.hidden}
    for mod in visible:
        yield _module_record(mod, with_report="report" in includes)
    # Custom content adds general stats columns through a module that is not kept when other custom content
    # files make their own modules
    if CUSTOM_CONTENT_ANCHOR in report.general_stats_modules.values() and not any(
        mod.anchor == CUSTOM_CONTENT_ANCHOR for mod in report.modules
    ):
        yield ModuleRecord(
            id=CUSTOM_CONTENT_ANCHOR,
            module_id=CUSTOM_CONTENT_ANCHOR,
            name="Custom content",
            origin="multiqc",
            custom_content=True,
            versions={},
        )

    yield SoftwareVersionsRecord(
        id=report.report_uuid, versions=report.software_versions, metadata=report.software_versions_metadata or None
    )
    yield from _data_sources_records(visible)

    module_by_plot = {s.plot_anchor: s.module_anchor for s in report.get_all_sections() if s.plot_anchor}
    if "tables" in includes:
        # current_plot_inputs also holds plots that are not in the report: removed sections, modules that
        # raised ModuleNoSamplesFound, or were excluded in an interactive rerun
        in_report = module_by_plot.keys() | ({GENERAL_STATS_ANCHOR} & report.plot_by_id.keys())
        tables = [
            (inputs, _column_orders(inputs, hidden))
            for anchor, inputs in report.current_plot_inputs.items()
            if isinstance(inputs, ViolinPlotInputData) and anchor in in_report
        ]
        for inputs, orders in tables:
            yield _table_record(inputs, orders, module_by_plot.get(inputs.anchor))
        for inputs, orders in tables:
            yield from _table_rows_records(inputs.anchor, inputs.dt, orders, chunk_size)

    if "plots" in includes:
        plots = [
            (plot, module_by_plot[anchor])
            for anchor, plot in report.current_plot_inputs.items()
            if isinstance(plot, PlotInputs) and anchor in module_by_plot
        ]
        for plot, module in plots:
            yield _plot_record(plot, module)
        for plot, _ in plots:
            yield from _plot_data_records(plot, chunk_size)

    if "raw" in includes:
        yield from _raw_records({mod.anchor for mod in visible}, data_dir, chunk_size)


def read_jsonl(path: Path) -> Iterator[Record]:
    """
    Records of a file written by export_jsonl, one at a time, without the end record.
    Raises ValueError after the last record if the file is incomplete.
    """
    n = 0
    end: EndRecord | None = None
    with gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8") as f:
        for line in f:
            if end is not None:
                raise ValueError("found records after the end record")
            record = record_adapter.validate_json(line)
            if isinstance(record, EndRecord):
                end = record
            else:
                n += 1
                yield record
    if end is None:
        raise ValueError("the file has no end record, so it is incomplete")
    if end.records != n:
        raise ValueError(f"the end record counts {end.records} records, but the file has {n}")


class JsonlLoader:
    @staticmethod
    def can_load(path: Path) -> bool:
        return path.name.endswith((".jsonl", ".jsonl.gz"))

    load = staticmethod(read_jsonl)


def export_jsonl(records: Iterable[Record], data_dir: Path) -> Path:
    path = data_dir / ("multiqc.jsonl.gz" if config.data_json_compress else "multiqc.jsonl")
    with (
        gzip.open(path, "wt", encoding="utf-8", compresslevel=6)
        if config.data_json_compress
        else path.open("w", encoding="utf-8")
    ) as f:
        for record in records:
            # A plugin's own nulls are kept, so that its records survive a merge unchanged
            f.write(record.model_dump_json(exclude_none=not isinstance(record, CustomRecord)) + "\n")
    return path


# Used when the entry points aren't installed, e.g. when running from a source checkout
_BUILTIN_EXPORTERS: dict[str, Exporter] = {"jsonl": export_jsonl}
_BUILTIN_LOADERS: dict[str, Any] = {"jsonl": JsonlLoader}


def data_loaders() -> list[Any]:
    """
    Objects with can_load(path) -> bool and load(path) -> Iterator[Record]
    """
    found: dict[str, Any] = {}
    for ep in entry_points(group="multiqc.data_loaders.v1"):
        try:
            found[ep.name] = ep.load()
        except Exception as e:
            log.warning(f"Could not load data loader '{ep.name}': {e}")
    return list((_BUILTIN_LOADERS | found).values())


def export(data_dir: Path) -> None:
    """
    Make the record stream once and send it to every exporter in config.data_export_formats
    """
    report.data_export_paths = []
    failed: Exception | None = None
    try:
        plugin_hooks.mqc_trigger("before_data_export")
        found = {ep.name: ep for ep in entry_points(group="multiqc.data_exporters.v1")}
        exporters: dict[str, Exporter] = {}
        for name in config.data_export_formats:
            if name in found:
                try:
                    exporters[name] = found[name].load()
                except Exception as e:
                    log.error(f"Could not load data exporter '{name}': {e}")
                    failed = failed or e
            elif name in _BUILTIN_EXPORTERS:
                exporters[name] = _BUILTIN_EXPORTERS[name]
            else:
                msg = f"Unknown data export format '{name}'. Available: {', '.join(_BUILTIN_EXPORTERS | found)}"
                if config.strict:
                    raise ValueError(msg)
                log.warning(msg)

        records: Iterable[Record] = iter_records(data_dir)
        if len(exporters) > 1:
            # ponytail: holds the whole stream in memory when there are several exporters. If that gets too big,
            # feed each exporter from its own bounded queue in a thread instead
            records = list(records)
        for name, fn in exporters.items():
            try:
                if path := fn(records, data_dir):
                    report.data_export_paths.append(path)
            except Exception as e:
                log.error(f"Data exporter '{name}' failed: {e}")
                failed = failed or e
    finally:
        report.data_export_filters = []
    plugin_hooks.mqc_trigger("after_data_export")
    if failed and config.strict:
        raise failed


def _run() -> Run:
    given = {k: v for k, v in (config.run_external or {}).items() if v is not None}
    external = {**report.loaded_external, **given}
    return Run(
        id=report.report_uuid,
        created_at=report.creation_date.astimezone(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z"),
        multiqc_version=config.version,
        title=config.title or None,
        subtitle=config.subtitle or None,
        comment=config.report_comment or None,
        # YAML can give dates or numbers; the report shows them as text
        header_info=[{str(k): str(v) for k, v in d.items()} for d in config.report_header_info or []],
        command=report.multiqc_command,
        merged_from=report.merged_from or None,
        external=External(**external) if external else None,
    )


def _module_record(mod: BaseMultiqcModule, with_report: bool) -> ModuleRecord:
    record = ModuleRecord(
        id=mod.anchor,
        module_id=mod.id,
        name=mod.name,
        origin=mod.origin,
        custom_content=mod.custom_content,
        versions={name: [v for _, v in versions] for name, versions in mod.versions.items()},
    )
    if with_report:
        record.info = mod.info
        record.intro = mod.intro
        record.comment = mod.comment
        # Rendered plot HTML is left out: plots are rebuilt from their inputs
        record.sections = [
            s.model_dump(mode="json", exclude_none=True, exclude={"plot"} if s.plot_anchor else None)
            for s in mod.sections
        ]
    return record


def _data_sources_records(modules: list[BaseMultiqcModule]) -> Iterator[DataSourcesRecord]:
    # Keys with no recorded module, e.g. from parquet files of older versions, belong to the module of that name
    by_name: dict[str, Anchor] = {}
    for mod in modules:
        by_name.setdefault(mod.name, mod.anchor)
    keys_by_module: dict[Anchor, list[str]] = {}
    for key in report.data_sources:
        if anchor := report.data_sources_modules.get(key) or by_name.get(key):
            keys_by_module.setdefault(anchor, []).append(key)
    for mod in modules:
        for key in keys_by_module.get(mod.anchor, []):
            if sources := {section: dict(by_sample) for section, by_sample in report.data_sources[key].items()}:
                yield DataSourcesRecord(id=mod.anchor, key=key if key != mod.name else None, sources=sources)


def _plot_record(inputs: PlotInputs, module: Anchor) -> PlotRecord:
    return PlotRecord(
        id=inputs.anchor,
        plot_type=cast(PlotTypeName, inputs.plot_type.value),
        module=module,
        pconfig=inputs.pconfig.model_dump(mode="json", exclude_none=True),
        cats=inputs.model_dump(mode="json", exclude_none=True, include={"cats"})["cats"]
        if isinstance(inputs, BarPlotInputData)
        else None,
        xcats=inputs.xcats if isinstance(inputs, HeatmapNormalizedInputData) else None,
    )


def _plot_data_records(inputs: PlotInputs, chunk_size: int) -> Iterator[PlotDataRecord]:
    field = PLOT_DATA_FIELDS[inputs.plot_type]
    heatmap = isinstance(inputs, HeatmapNormalizedInputData)
    data: list[Any] = getattr(inputs, field)
    datasets: list[Any] = [data] if heatmap else data
    group_labels = getattr(inputs, "group_labels", None) or []
    offset_groups = getattr(inputs, "offset_groups", None) or []
    for i, dataset in enumerate(datasets):
        by_sample = isinstance(dataset, Mapping)
        items = list(dataset.items()) if by_sample else dataset
        # At least one record per dataset, so that a reader knows about empty ones
        for start in range(0, max(len(items), 1), chunk_size):
            end = start + chunk_size
            chunk = dict(items[start:end]) if by_sample else items[start:end]
            # Not JSON mode: it turns NaN in untyped fields into None. Defaults come back when the models are rebuilt
            dumped = inputs.model_copy(update={field: chunk if heatmap else [chunk]}).model_dump(
                exclude_none=True, exclude_defaults=True, include={field}
            )[field]
            yield PlotDataRecord(
                id=inputs.anchor,
                dataset=i,
                data=dumped if heatmap else dumped[0],
                group_labels=group_labels[i][start:end] if i < len(group_labels) else None,
                offset_groups={s: offset_groups[i][s] for s in chunk if s in offset_groups[i]}
                if i < len(offset_groups)
                else None,
                ycats=inputs.ycats[start:end] if isinstance(inputs, HeatmapNormalizedInputData) else None,
            )


def merge_raw(old: RawRecord | None, new: RawRecord) -> RawRecord:
    """
    The same raw section from two runs: samples are merged, the newer winning; other shapes are replaced
    """
    if old is None or not (old.shape.startswith("sample_") and new.shape.startswith("sample_")):
        return new
    shape: RawShape = "sample_nested" if "sample_nested" in (old.shape, new.shape) else "sample_scalar"
    return new.model_copy(update={"data": {**old.data, **new.data}, "shape": shape})


def _raw_shape(data: Any) -> RawShape:
    if isinstance(data, dict) and all(isinstance(v, dict) for v in data.values()):
        nested = any(isinstance(x, (dict, list)) for v in data.values() for x in v.values())
        return "sample_nested" if nested else "sample_scalar"
    if isinstance(data, list) and all(isinstance(v, (dict, list)) for v in data):
        return "rows"
    return "other"


def _raw_records(modules: set[Anchor], data_dir: Path, chunk_size: int) -> Iterator[RawRecord]:
    current = {
        entry: key for key, entry in report.saved_raw_data_keys.items() if entry and (data_dir / f"{key}.json").exists()
    }
    for module, section in {**dict.fromkeys(report.loaded_raw_data), **dict.fromkeys(current)}:
        if module not in modules:
            continue
        _, raw = report.loaded_raw_data.get((module, section), (None, None))
        if key := current.get((module, section)):
            with (data_dir / f"{key}.json").open(encoding="utf-8") as f:
                data = json.load(f)
            raw = merge_raw(
                raw, RawRecord(id=module, section=section, shape=_raw_shape(data), source_key=key, data=data)
            )
        assert raw is not None
        if raw.shape == "other":
            yield raw
            continue
        items = raw.data if raw.shape == "rows" else list(raw.data.items())
        for start in range(0, max(len(items), 1), chunk_size):
            chunk = items[start : start + chunk_size]
            yield raw.model_copy(update={"data": chunk if raw.shape == "rows" else dict(chunk)})


def _table_record(
    inputs: ViolinPlotInputData, orders: dict[SectionKey, list[ColumnKey]], module: Anchor | None
) -> TableRecord:
    sections: dict[str, TableSection] = {}
    for key, column_order in orders.items():
        section = inputs.dt.section_by_id[key]
        rows = [row for group_rows in section.rows_by_sgroup.values() for row in group_rows]
        columns: dict[str, Column] = {}
        for col_key in column_order:
            meta = section.column_by_key[col_key]
            cells = [row.data[col_key] for row in rows if col_key in row.data]
            columns[col_key] = Column(
                **meta.model_dump(mode="json", exclude_none=True),
                dtype=_dtype(_value(cell.raw) for cell in cells),
                modified=any(not _same(cell.raw, cell.mod) for cell in cells),
            )
        sections[key] = TableSection(
            module=report.general_stats_modules.get(key) if inputs.anchor == GENERAL_STATS_ANCHOR else None,
            columns=columns,
            column_order=list(column_order),
        )
    return TableRecord(
        id=inputs.anchor,
        module=module,
        show_table_by_default=inputs.show_table_by_default,
        # The table's own copy, which the report renders from
        pconfig=inputs.dt.pconfig.model_dump(mode="json", exclude_none=True),
        sections=sections,
    )


def _table_rows_records(
    anchor: Anchor, dt: DataTable, orders: dict[SectionKey, list[ColumnKey]], chunk_size: int
) -> Iterator[TableRowsRecord]:
    for key, column_order in orders.items():
        section = dt.section_by_id[key]
        grouped_rows = [(group, row) for group, rows in section.rows_by_sgroup.items() for row in rows]
        for start in range(0, len(grouped_rows), chunk_size):
            rows: list[TableRow] = []
            for group, row in grouped_rows[start : start + chunk_size]:
                display = {
                    k: d
                    for k in column_order
                    if k in row.data and (d := _display(row.data[k], section.column_by_key[k])) is not None
                }
                rows.append(
                    TableRow(
                        sample=row.sample,
                        values=[_value(row.data[k].raw) if k in row.data else None for k in column_order],
                        group=group if group != row.sample else None,
                        display=display or None,
                    )
                )
            yield TableRowsRecord(id=anchor, section=key, rows=rows)


def _display(cell: Cell, column: ColumnMeta) -> Display | None:
    """
    What the report shows, when the column definition can't reproduce it from the raw value
    """
    expected = _process_and_format_value(cell.raw, column, parse_numeric=False)
    # NaN and infinity are written as null, like a missing cell
    finite = not isinstance(cell.raw, float) or math.isfinite(cell.raw)
    if _same(expected.mod, cell.mod) and expected.fmt == cell.fmt and finite:
        return None
    return Display(mod=_value(cell.mod), fmt=cell.fmt)


def _same(a: ValueT, b: ValueT) -> bool:
    # 0 == 0.0, but the report shows them differently
    if type(a) is not type(b):
        return False
    return a == b or (isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b))


def _column_orders(inputs: ViolinPlotInputData, hidden: set[Anchor]) -> dict[SectionKey, list[ColumnKey]]:
    keys = list(inputs.dt.section_by_id)
    orders: dict[SectionKey, list[ColumnKey]] = {key: [] for key in keys}
    for section_idx, col_key, _ in inputs.dt.get_headers_in_order():
        orders[keys[section_idx]].append(col_key)
    if inputs.anchor == GENERAL_STATS_ANCHOR:
        # Modules hidden by an interactive rerun keep their general stats columns in the report
        orders = {k: v for k, v in orders.items() if report.general_stats_modules.get(k) not in hidden}
    return orders


def _value(v: ValueT) -> ValueT:
    # A numpy integer would otherwise be written as a float
    return v.item() if isinstance(v, np.generic) else v


def _dtype(values: Iterable[ValueT]) -> DType | None:
    types = {_DTYPES.get(type(v), "mixed") for v in values}
    if types == {"int", "float"}:
        return "float"
    if len(types) == 1:
        return types.pop()
    return "mixed" if types else None
