"""
Version 2 of the JSON data export, multiqc.jsonl.gz: JSON Lines with one typed record
per line. The JSON Schema in multiqc/schemas/multiqc-json-v2.json describes one line.

Record order: header, module, table, table_rows, end. Every line starts with
{"type":"<type>","id":"<id>"}, so a reader can skip records without parsing them.
"""

import gzip
import math
from collections.abc import Iterable, Iterator
from datetime import timezone
from pathlib import Path
from typing import Annotated, Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, TypeAdapter

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule
from multiqc.plots.table_object import Cell, ColumnMeta, DataTable, ValueT, _process_and_format_value
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import Anchor, ColumnKey, SectionKey

SCHEMA_VERSION: Literal[2] = 2
CHUNK_SIZE = 1000  # rows per table_rows record, so that no line grows with the number of samples
GENERAL_STATS_ANCHOR = Anchor("general_stats_table")

Block = Literal["report", "tables"]
DType = Literal["int", "float", "str", "bool", "mixed"]
_DTYPES: dict[type, DType] = {bool: "bool", int: "int", float: "float", str: "str"}


class Run(BaseModel):
    id: str
    created_at: str = Field(description="ISO 8601, UTC")
    multiqc_version: str
    title: str | None = None
    subtitle: str | None = None
    comment: str | None = None
    header_info: list[dict[str, str]] = []
    command: str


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
    title: str | None = None
    show_table_by_default: bool
    pconfig: dict[str, Any]
    sections: dict[str, TableSection]


class Display(BaseModel):
    mod: ValueT | None = None
    fmt: str


class TableRowsRecord(BaseModel):
    type: Literal["table_rows"] = "table_rows"
    id: str = Field(description="Table anchor")
    section: str
    rows: dict[str, list[ValueT | None]] = Field(description="Raw values, in column_order. NaN is null")
    groups: dict[str, str] | None = Field(None, description="Sample group of each row, if any differ from the row")
    display: dict[str, dict[str, Display]] | None = Field(
        None,
        description=(
            "Column, then row: the value and text the report shows, where the column definition "
            "can't reproduce them from the raw value (a modify or format function was applied)"
        ),
    )


class EndRecord(BaseModel):
    type: Literal["end"] = "end"
    id: str = Field(description="Run ID")
    records: int = Field(description="Number of lines before this one")


Record = Annotated[
    HeaderRecord | ModuleRecord | TableRecord | TableRowsRecord | EndRecord,
    Field(discriminator="type"),
]
record_adapter: TypeAdapter[Record] = TypeAdapter(Record)


def json_schema() -> dict[str, Any]:
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "MultiQC data export, one line of multiqc.jsonl",
        **record_adapter.json_schema(),
    }


def iter_records(chunk_size: int = CHUNK_SIZE) -> Iterator[HeaderRecord | ModuleRecord | TableRecord | TableRowsRecord]:
    includes: list[Block] = [b for b in ("report", "tables") if b in config.data_json_include]
    yield HeaderRecord(id=report.report_uuid, run=_run(), includes=includes)

    for mod in report.modules:
        if not mod.hidden:
            yield _module_record(mod, with_report="report" in includes)

    if "tables" in includes:
        module_by_plot = {s.plot_anchor: s.module_anchor for s in report.get_all_sections() if s.plot_anchor}
        # current_plot_inputs also holds plots that are not in the report: removed sections, modules that
        # raised ModuleNoSamplesFound, or were excluded in an interactive rerun
        in_report = module_by_plot.keys() | ({GENERAL_STATS_ANCHOR} & report.plot_by_id.keys())
        tables = [
            (inputs, _column_orders(inputs.dt))
            for anchor, inputs in report.current_plot_inputs.items()
            if isinstance(inputs, ViolinPlotInputData) and anchor in in_report
        ]
        for inputs, orders in tables:
            yield _table_record(inputs, orders, module_by_plot.get(inputs.anchor))
        for inputs, orders in tables:
            yield from _table_rows_records(inputs.anchor, inputs.dt, orders, chunk_size)


def write_jsonl(data_dir: Path, chunk_size: int = CHUNK_SIZE) -> Path:
    path = data_dir / ("multiqc.jsonl.gz" if config.data_json_compress else "multiqc.jsonl")
    with (
        gzip.open(path, "wt", encoding="utf-8", compresslevel=6)
        if config.data_json_compress
        else path.open("w", encoding="utf-8")
    ) as f:
        for n, record in enumerate(iter_records(chunk_size), 1):
            f.write(record.model_dump_json(exclude_none=True) + "\n")
        f.write(EndRecord(id=report.report_uuid, records=n).model_dump_json() + "\n")
    return path


def _run() -> Run:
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
        record.sections = [s.model_dump(mode="json", exclude_none=True, exclude={"plot"}) for s in mod.sections]
    return record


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
        title=inputs.pconfig.title,
        show_table_by_default=inputs.show_table_by_default,
        pconfig=inputs.pconfig.model_dump(mode="json", exclude_none=True),
        sections=sections,
    )


def _table_rows_records(
    anchor: Anchor, dt: DataTable, orders: dict[SectionKey, list[ColumnKey]], chunk_size: int
) -> Iterator[TableRowsRecord]:
    for key, column_order in orders.items():
        section = dt.section_by_id[key]
        grouped_rows = [(group, row) for group, rows in section.rows_by_sgroup.items() for row in rows]
        for start in range(0, len(grouped_rows), chunk_size):
            chunk = grouped_rows[start : start + chunk_size]
            groups = {row.sample: group for group, row in chunk if group != row.sample}
            display: dict[str, dict[str, Display]] = {}
            for _, row in chunk:
                for k, cell in row.data.items():
                    if (d := _display(cell, section.column_by_key[k])) is not None:
                        display.setdefault(k, {})[row.sample] = d
            yield TableRowsRecord(
                id=anchor,
                section=key,
                rows={
                    row.sample: [_value(row.data[k].raw) if k in row.data else None for k in column_order]
                    for _, row in chunk
                },
                groups=groups or None,
                display=display or None,
            )


def _display(cell: Cell, column: ColumnMeta) -> Display | None:
    """
    What the report shows, when the column definition can't reproduce it from the raw value
    """
    expected = _process_and_format_value(cell.raw, column, parse_numeric=False)
    if _same(expected.mod, cell.mod) and expected.fmt == cell.fmt:
        return None
    return Display(mod=_value(cell.mod), fmt=cell.fmt)


def _same(a: ValueT, b: ValueT) -> bool:
    return a == b or (isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b))


def _column_orders(dt: DataTable) -> dict[SectionKey, list[ColumnKey]]:
    keys = list(dt.section_by_id)
    orders: dict[SectionKey, list[ColumnKey]] = {key: [] for key in keys}
    for section_idx, col_key, _ in dt.get_headers_in_order():
        orders[keys[section_idx]].append(col_key)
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
