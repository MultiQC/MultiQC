"""
Special case MultiQC module to load multiqc.jsonl.gz or multiqc.parquet
It allows rerunning MultiQC when original data is gone, as well as extend
existing reports with new data.
"""

# Deferred until first use on Python 3.15+ (PEP 810 lazy imports); ignored on older versions
__lazy_modules__ = ["polars"]

import json
import logging
import math
from collections import Counter
from collections.abc import Iterator
from datetime import datetime, timezone
from functools import cached_property, reduce
from pathlib import Path
from typing import Any, cast

import packaging.version
import polars as pl

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule, Section
from multiqc.core import data_export, plot_data_store
from multiqc.core.software_versions import parse_version, sort_versions
from multiqc.modules.fastqc.sequence_content import restore_sequence_content
from multiqc.plots.bargraph import BarPlotInputData
from multiqc.plots.box import BoxPlotInputData
from multiqc.plots.heatmap import HeatmapNormalizedInputData
from multiqc.plots.linegraph import LinePlotNormalizedInputData
from multiqc.plots.plot import NormalizedPlotInputData, Plot
from multiqc.plots.scatter import ScatterNormalizedInputData
from multiqc.plots.table_object import (
    Cell,
    ColumnMeta,
    DataTable,
    InputRow,
    TableConfig,
    _process_and_format_value,
)
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import (
    Anchor,
    ColumnKey,
    ModuleId,
    PlotType,
    SampleGroup,
    SampleName,
    SectionKey,
    SoftwareVersionMetadata,
)

log = logging.getLogger(__name__)


def _as_utc(date: datetime) -> datetime:
    """Parquet stores naive UTC dates"""
    return date if date.tzinfo else date.replace(tzinfo=timezone.utc)


def create_plot_input_data_only(plot_input_data_dict: dict) -> NormalizedPlotInputData:
    """
    Create only the plot input data object from a dictionary, without creating the plot object.
    """

    # Process the JSON data to replace NaN markers with proper NaN values
    def replace_nan_markers(obj: Any) -> Any:
        import math

        if isinstance(obj, str) and obj == "__NAN__MARKER__":
            return math.nan
        elif isinstance(obj, dict):
            return {k: replace_nan_markers(v) for k, v in obj.items()}
        elif isinstance(obj, list):
            return [replace_nan_markers(i) for i in obj]
        return obj

    # Ensure we're working with a dictionary and apply the replacement to each value
    if not isinstance(plot_input_data_dict, dict):
        raise TypeError(f"Expected a dictionary, got {type(plot_input_data_dict)}")

    processed_dict = {k: replace_nan_markers(v) for k, v in plot_input_data_dict.items()}
    plot_type = PlotType.from_str(processed_dict["plot_type"])
    if plot_type not in _INPUT_CLASSES:
        raise ValueError(f"Unknown plot type: {plot_type}")
    return _INPUT_CLASSES[plot_type](**processed_dict)


_INPUT_CLASSES: dict[PlotType, type[NormalizedPlotInputData]] = {
    PlotType.LINE: LinePlotNormalizedInputData,
    PlotType.BAR: BarPlotInputData,
    PlotType.BOX: BoxPlotInputData,
    PlotType.HEATMAP: HeatmapNormalizedInputData,
    PlotType.VIOLIN: ViolinPlotInputData,
    PlotType.TABLE: ViolinPlotInputData,
    PlotType.SCATTER: ScatterNormalizedInputData,
}


def create_plot_from_input_data(plot_input: NormalizedPlotInputData) -> Plot | str | None:
    """
    Create a plot object from plot input data.
    """
    if plot_input.plot_type == PlotType.LINE:
        from multiqc.plots.linegraph import LinePlot

        return LinePlot.from_inputs(cast(LinePlotNormalizedInputData, plot_input))
    elif plot_input.plot_type == PlotType.BAR:
        from multiqc.plots.bargraph import BarPlot

        return BarPlot.from_inputs(cast(BarPlotInputData, plot_input))
    elif plot_input.plot_type == PlotType.VIOLIN or plot_input.plot_type == PlotType.TABLE:
        from multiqc.plots.violin import ViolinPlot

        return ViolinPlot.from_inputs(cast(ViolinPlotInputData, plot_input))
    elif plot_input.plot_type == PlotType.BOX:
        from multiqc.plots.box import BoxPlot

        return BoxPlot.from_inputs(cast(BoxPlotInputData, plot_input))
    elif plot_input.plot_type == PlotType.SCATTER:
        from multiqc.plots.scatter import ScatterPlot

        return ScatterPlot.from_inputs(cast(ScatterNormalizedInputData, plot_input))
    elif plot_input.plot_type == PlotType.HEATMAP:
        from multiqc.plots.heatmap import HeatmapPlot

        return HeatmapPlot.from_inputs(cast(HeatmapNormalizedInputData, plot_input))
    else:
        log.warning(f"Unknown plot type {plot_input.plot_type}, cannot create plot object")
        return None


def load_plot_input(plot_input_data_dict: dict) -> tuple[NormalizedPlotInputData, Plot | str | None]:
    """
    Load plot input data and create plot object from a dictionary.
    This function combines create_plot_input_data_only and create_plot_from_input_data.
    """
    plot_input = create_plot_input_data_only(plot_input_data_dict)
    plot = create_plot_from_input_data(plot_input)
    return plot_input, plot


def read_records(
    records: Iterator[data_export.Record],
) -> tuple[
    data_export.Run,
    dict[str, Any],
    list[NormalizedPlotInputData],
    list[data_export.RawRecord],
    list[data_export.CustomRecord],
]:
    """
    Read the records of a run, as a data loader gives them, into the run info, report metadata in the shape that
    plot_data_store.get_report_metadata() gives for parquet, plot inputs, raw sections with their chunks joined,
    and plugin records
    """
    header = next(records, None)
    if not isinstance(header, data_export.HeaderRecord):
        raise ValueError("the file doesn't start with a header record")  # noqa: TRY004
    if missing := [b for b in ("report", "tables", "plots") if b not in header.includes]:
        raise ValueError(
            f"it can't be used to re-run MultiQC, as it was written without {', '.join(missing)} "
            "(see the data_json_include config option)"
        )
    created_at = header.run.created_at
    metadata: dict[str, Any] = {
        "modules": [],
        "data_sources": {},
        "data_source_labels": {},
        "general_stats_modules": {},
        "creation_date": created_at,
    }
    module_names: dict[str, str] = {}
    tables: dict[str, _Table] = {}
    plots: dict[str, dict[str, Any]] = {}
    raw: dict[tuple[str, str], data_export.RawRecord] = {}
    custom: list[data_export.CustomRecord] = []
    for record in records:
        if isinstance(record, data_export.ModuleRecord):
            module_names[record.id] = record.name
            # The writer adds a module without sections for custom content general stats columns
            # that no module in the report holds
            if record.sections is not None:
                metadata["modules"].append(
                    {"anchor": record.id, **record.model_dump(exclude_none=True, exclude={"type", "id"})}
                )
        elif isinstance(record, data_export.SoftwareVersionsRecord):
            metadata["software_versions"] = record.versions
            metadata["software_versions_metadata"] = record.model_dump(include={"metadata"})["metadata"] or {}
        elif isinstance(record, data_export.DataSourcesRecord):
            metadata["data_sources"][record.id] = record.sources
            metadata["data_source_labels"][record.id] = record.label or module_names.get(record.id, record.id)
        elif isinstance(record, data_export.TableRecord):
            tables[record.id] = _Table(record)
            if record.id == data_export.GENERAL_STATS_ANCHOR:
                for key, section in record.sections.items():
                    if section.module:
                        metadata["general_stats_modules"][key] = section.module
        elif isinstance(record, data_export.TableRowsRecord):
            tables[record.id].add_rows(record)
        elif isinstance(record, data_export.PlotRecord):
            plots[record.id] = {
                "anchor": record.id,
                "plot_type": record.plot_type,
                "pconfig": record.pconfig,
                "creation_date": created_at,
                data_export.PLOT_DATA_FIELDS[PlotType(record.plot_type)]: [],
                **record.model_dump(exclude_none=True, include={"cats", "xcats"}),
            }
        elif isinstance(record, data_export.PlotDataRecord):
            _add_plot_data(plots[record.id], record)
        elif isinstance(record, data_export.RawRecord):
            if (prev := raw.get((record.id, record.section))) is None:
                raw[(record.id, record.section)] = record
            else:
                _join(prev.data, record.data)
        elif isinstance(record, data_export.CustomRecord):
            custom.append(record)

    plot_inputs: list[NormalizedPlotInputData] = [table.inputs(created_at) for table in tables.values()]
    # Popped so that each dump is freed once its inputs are built
    while plots:
        dump = plots.pop(next(iter(plots)))
        plot_type = PlotType(dump["plot_type"])
        if plot_type == PlotType.LINE:
            dump["sample_names"] = list(dict.fromkeys(s["name"] for ds in dump["data"] for s in ds))
        plot_inputs.append(_INPUT_CLASSES[plot_type](**dump))
    return header.run, metadata, plot_inputs, list(raw.values()), custom


class _Table:
    """
    A table record and its rows. Cells keep the shown value and text from the file, so modify and
    format are not applied twice
    """

    def __init__(self, record: data_export.TableRecord):
        self.record = record
        # Unset fields are left out, so null here was NaN or infinity
        self.headers: dict[SectionKey, dict[ColumnKey, dict[str, Any]]] = {
            SectionKey(key): {
                ColumnKey(k): {f: _nan(v) for f, v in s.columns[k].model_dump(exclude={"dtype", "modified"}).items()}
                for k in s.column_order
            }
            for key, s in record.sections.items()
        }
        self.data: dict[SectionKey, dict[SampleGroup, list[InputRow]]] = {key: {} for key in self.headers}

    def add_rows(self, record: data_export.TableRowsRecord) -> None:
        key = SectionKey(record.section)
        columns = {k: ColumnMeta.model_validate(dict(h)) for k, h in self.headers[key].items()}
        for r in record.rows:
            # Empty cells are kept as None, so that DataTable.create keeps columns that have no values
            row = InputRow(sample=SampleName(r.sample), data=dict.fromkeys(columns))
            display = r.display or {}
            for (k, column), raw in zip(columns.items(), r.values, strict=True):
                if shown := display.get(k):
                    row.data[k] = Cell(raw=_nan(raw), mod=_nan(shown.mod), fmt=shown.fmt)
                elif raw is not None:
                    row.data[k] = _process_and_format_value(raw, column, parse_numeric=False)
            self.data[key].setdefault(SampleGroup(r.group or r.sample), []).append(row)

    def inputs(self, created_at: str) -> ViolinPlotInputData:
        """Built like the parquet loader does, so the config of this run applies to the columns"""
        pconfig = TableConfig.model_validate(self.record.pconfig)
        dt = DataTable.create(
            self.data,  # type: ignore[arg-type]
            pconfig.id,
            Anchor(f"{self.record.id}_table"),
            pconfig.model_copy(),
            self.headers,  # type: ignore[arg-type]
        )
        return ViolinPlotInputData(
            anchor=Anchor(self.record.id),
            plot_type=PlotType.VIOLIN,
            pconfig=pconfig,
            creation_date=created_at,
            dt=dt,
            show_table_by_default=self.record.show_table_by_default,
        )


def _add_plot_data(dump: dict[str, Any], record: data_export.PlotDataRecord) -> None:
    plot_type = PlotType(dump["plot_type"])
    data = _non_finite(plot_type, record.data)
    if plot_type == PlotType.HEATMAP:
        dump["rows"].extend(data)
        dump.setdefault("ycats", []).extend(record.ycats or [])
        return
    _extend(dump[data_export.PLOT_DATA_FIELDS[plot_type]], record.dataset, data)
    if record.group_labels is not None:
        _extend(dump.setdefault("group_labels", []), record.dataset, record.group_labels)
    if record.offset_groups is not None:
        _extend(dump.setdefault("offset_groups", []), record.dataset, record.offset_groups)


def _extend(datasets: list[Any], idx: int, chunk: dict[str, Any] | list[Any]) -> None:
    if idx == len(datasets):
        datasets.append(chunk)
    else:
        _join(datasets[idx], chunk)


def _join(data: dict[str, Any] | list[Any], chunk: dict[str, Any] | list[Any]) -> None:
    if isinstance(data, dict):
        data.update(chunk)
    else:
        data.extend(chunk)


def _non_finite(plot_type: PlotType, chunk: Any) -> Any:
    """
    NaN and infinities are written as strings. Restore them where the plot inputs hold numbers only: names and
    categorical x values can be the text "NaN"
    """
    if plot_type in (PlotType.BAR, PlotType.BOX, PlotType.HEATMAP):
        return _floats(chunk)
    if plot_type == PlotType.LINE:
        return [{**series, "pairs": [[x, _float(y)] for x, y in series["pairs"]]} for series in chunk]
    if plot_type == PlotType.SCATTER:
        return {
            s: [_xy_float(p) for p in points] if isinstance(points, list) else _xy_float(points)
            for s, points in chunk.items()
        }
    return chunk


def _floats(x: Any) -> Any:
    if isinstance(x, dict):
        return {k: _floats(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_floats(v) for v in x]
    return _float(x)


def _xy_float(point: dict[str, Any]) -> dict[str, Any]:
    return {k: _float(v) if k in ("x", "y") else v for k, v in point.items()}


def _float(v: Any) -> Any:
    return float(v) if v in ("NaN", "Infinity", "-Infinity") else v


def _nan(v: Any) -> Any:
    return math.nan if v is None else v


class LoadMultiqcData(BaseMultiqcModule):
    def __init__(self):
        super().__init__(
            name="MultiQC Data",
            anchor=Anchor("multiqc_data"),
            info="loads multiqc data",
        )

        self.collected_software_versions: dict[tuple[str, str], list[str]] = {}
        self.plot_inputs: dict[Anchor, list[NormalizedPlotInputData]] = {}
        self.raw_by_run: list[tuple[datetime, list[data_export.RawRecord]]] = []

        files_by_run: dict[Path, list[Path]] = {}
        for f in self.find_log_files("multiqc_data", filecontents=False):
            path = Path(f["root"]) / f["fn"]
            # Search patterns for data exports end in multiqc.<format>
            head, sep, _ = path.name.rpartition("multiqc.")
            stem = head if sep else path.name
            files_by_run.setdefault(path.parent / stem, []).append(path)
        if files_by_run:
            for paths in files_by_run.values():
                # One file per run: multiqc.jsonl.gz, then other formats, then multiqc.parquet if those fail
                paths = sorted(paths, key=lambda p: (p.suffix == ".parquet", p.suffix != ".gz"))
                for i, path in enumerate(paths):
                    try:
                        (self.load_parquet_file if path.suffix == ".parquet" else self.load_records)(path)
                    except Exception as e:
                        if i + 1 < len(paths):
                            log.warning(f"Not loading {path}: {e}. Trying {paths[i + 1].name} instead")
                            continue
                        log.error(f"Error loading data from {path}: {e}")
                        if config.strict:
                            raise
                    else:
                        report.loaded_runs += 1
                        for skipped in paths[i + 1 :]:
                            log.info(f"Skipping {skipped}: loaded {path.name} of the same run instead")
                    break

            # Only a re-run of one file, by this or an earlier call, keeps the identity that its launcher gave it
            if report.loaded_runs > 1:
                report.loaded_external = {}

            # After loading all files, process and deduplicate software versions
            self._process_collected_software_versions()

            self._merge_plot_inputs()
            self._merge_raw()
            # After all files are loaded and merged, create plot objects once
            self._create_plot_objects()

    def load_parquet_file(self, path: str | Path) -> None:
        """
        Load a multiqc.parquet file containing all report data.
        """
        path = Path(path)
        assert path.suffix == ".parquet"
        log.debug(f"Loading report data from parquet file: {path}")

        df = pl.read_parquet(path)
        metadata = plot_data_store.get_report_metadata(df)
        if metadata is None:
            log.error(f"Failed to extract metadata from parquet file: {path}")
            return

        self._load_metadata(metadata, path)

        # Load plot input data from plot_input rows in the dataframe
        if "type" in df.columns and "plot_input_data" in df.columns:
            plot_input_rows = df.filter(pl.col("type") == "plot_input")
            for row in plot_input_rows.iter_rows(named=True):
                anchor = Anchor(str(row["anchor"]))
                plot_input_data_dict = json.loads(row["plot_input_data"])
                try:
                    self._add_plot_input(anchor, create_plot_input_data_only(plot_input_data_dict))
                except Exception as e:
                    log.error(f"Error loading plot input data {anchor}: {e}")
                    if config.strict:
                        raise

    @cached_property
    def data_loaders(self) -> list[Any]:
        return data_export.data_loaders()

    def load_records(self, path: Path) -> None:
        """
        Load a data export with the first data loader that can read it
        """
        loader = next((loader for loader in self.data_loaders if loader.can_load(path)), None)
        if loader is None:
            raise ValueError("no data loader can read it")
        log.debug(f"Loading report data from {path}")
        run, metadata, plot_inputs, raw, custom = read_records(loader.load(path))
        self._load_metadata(metadata, path)
        for plot_input in plot_inputs:
            self._add_plot_input(plot_input.anchor, plot_input)
        self.raw_by_run.append((_as_utc(datetime.fromisoformat(run.created_at.replace("Z", "+00:00"))), raw))
        # The same run can come in more than once, e.g. a file and another file merged from it
        report.loaded_custom_records = list(
            {r.model_dump_json(): r for r in [*report.loaded_custom_records, *custom]}.values()
        )
        report.loaded_external = run.external.model_dump(exclude_none=True) if run.external else {}
        sources = [
            *report.merged_from,
            data_export.SourceRun(id=run.id, external=run.external),
            *(run.merged_from or []),
        ]
        report.merged_from = list({s.id: s for s in sources}.values())

    def _load_metadata(self, metadata: dict[str, Any], path: Path) -> None:
        """
        Load modules, software versions, data sources and the creation date from metadata in the shape
        that plot_data_store.get_report_metadata() gives
        """
        # Data sources first: the modules loop below pops name and anchor
        if "data_sources" in metadata:
            anchor_by_key: dict[str, str] = {}
            labels = metadata.get("data_source_labels")
            if labels is None:
                # Older files key data sources by module name
                modules = metadata.get("modules", [])
                name_counts = Counter(m["name"] for m in modules)
                anchor_by_key = {m["name"]: m["anchor"] for m in modules if name_counts[m["name"]] == 1}
                labels = {anchor_by_key.get(key, key): key for key in metadata["data_sources"]}
            report.data_source_labels.update(labels)
            for key, source_dict in metadata["data_sources"].items():
                anchor = anchor_by_key.get(key, key)
                for section_name, sources in source_dict.items():
                    report.data_sources[anchor][section_name].update(sources)

        # Load modules
        if "modules" in metadata:
            for mod_dict in metadata["modules"]:
                # Extract module data first so we can use it for section defaults
                anchor = mod_dict.get("anchor", "")
                name = mod_dict.get("name", "")
                info = mod_dict.get("info", "")
                intro = mod_dict.get("intro", "")
                comment = mod_dict.get("comment", "")

                # Create sections, providing default values for missing required fields
                sections = []
                for section_data in mod_dict.pop("sections"):
                    # Ensure required fields have default values if missing
                    section_data.setdefault("id", section_data.get("anchor", ""))
                    section_data.setdefault("module", name)  # Use the module name
                    section_data.setdefault("module_anchor", anchor)  # Use the module anchor
                    section_data.setdefault("description", "")
                    sections.append(Section(**section_data))

                # Convert versions to expected format
                versions: dict[str, list[tuple[packaging.version.Version | None, str]]] = {}
                if "versions" in mod_dict:
                    versions_data = mod_dict.pop("versions")
                    versions = {
                        name: [(None, version) for version in versions] for name, versions in versions_data.items()
                    }

                # Remove already extracted data from mod_dict
                mod_dict.pop("anchor", None)
                mod_dict.pop("name", None)
                mod_dict.pop("info", None)
                mod_dict.pop("intro", None)
                mod_dict.pop("comment", None)

                # Special handling for Software Versions modules - skip them to avoid duplicates
                if anchor == "multiqc_software_versions" and name == "Software Versions":
                    # Extract software versions from the HTML content
                    if sections:
                        log.debug("Extracting software versions from HTML content in parquet file")
                        import re

                        for section in sections:
                            if section.content:
                                # Parse the HTML table to extract software versions
                                # Look for table rows with pattern: <td>Software</td><td><samp>Version</samp></td>
                                row_pattern = r"<tr><td>([^<]+)</td><td><samp>([^<]+)</samp></td></tr>"
                                matches = re.findall(row_pattern, section.content)

                                for software_name, version in matches:
                                    # Collect software versions for later processing
                                    self.collected_software_versions.setdefault(
                                        (software_name, software_name), []
                                    ).append(version)
                                    log.debug(f"Collected software version: {software_name} = {version}")

                    log.debug(
                        "Skipping Software Versions module from parquet file - extracted data to global software_versions"
                    )
                    continue  # Skip adding this module to report.modules

                # Create module
                # Reconstructed from a previous run; license metadata is restored separately
                mod = BaseMultiqcModule(name=name, anchor=Anchor(anchor), info=info, license=None, license_url=None)
                mod.sections = sections
                mod.versions = versions
                # Already formatted when saved
                mod.info = info
                mod.intro = intro
                mod.comment = comment
                mod.origin = mod_dict.get("origin")
                mod.custom_content = mod_dict.get("custom_content", False)
                if module_id := mod_dict.get("module_id"):
                    mod.id = ModuleId(module_id)

                # Check for duplicate modules and merge if found (same logic as exec_modules.py)
                existing_mod = None
                for prev_mod in report.modules:
                    if prev_mod.anchor == mod.anchor:
                        existing_mod = prev_mod
                        break

                if existing_mod:
                    # Merge the existing module into the new one
                    mod.merge(existing_mod)  # This only merges versions

                    # Merge sections based on anchor - keep all unique sections from both modules
                    existing_sections = {s.anchor: s for s in existing_mod.sections}
                    new_sections = {s.anchor: s for s in mod.sections}

                    merged_sections = []
                    all_section_anchors = list(existing_sections) + [
                        anchor for anchor in new_sections if anchor not in existing_sections
                    ]

                    for section_anchor in all_section_anchors:
                        if section_anchor in existing_sections and section_anchor in new_sections:
                            # Both modules have this section - merge content if different
                            existing_section = existing_sections[section_anchor]
                            new_section = new_sections[section_anchor]

                            # Determine which section has actual data
                            existing_has_data = existing_section.plot_anchor is not None or (
                                existing_section.content and existing_section.content.strip()
                            )
                            new_has_data = new_section.plot_anchor is not None or (
                                new_section.content and new_section.content.strip()
                            )

                            if existing_has_data and not new_has_data:
                                # Existing section has data, new section is empty - use existing
                                merged_sections.append(existing_section)
                            elif new_has_data and not existing_has_data:
                                # New section has data, existing section is empty - use new
                                merged_sections.append(new_section)
                            elif existing_has_data and new_has_data:
                                # Both sections have data - perform proper merging
                                # Combine content if it's different
                                merged_content = new_section.content
                                if existing_section.content and existing_section.content != new_section.content:
                                    # If content is different, append existing content to new content
                                    if merged_content:
                                        merged_content = merged_content + "\n\n" + existing_section.content
                                    else:
                                        merged_content = existing_section.content

                                # Preserve plot-related attributes from whichever section has them
                                merged_plot_anchor = new_section.plot_anchor or existing_section.plot_anchor

                                # Create merged section with combined content
                                merged_section = Section(
                                    name=new_section.name,
                                    anchor=new_section.anchor,
                                    id=new_section.id,
                                    description=new_section.description,
                                    module=new_section.module,
                                    module_anchor=new_section.module_anchor,
                                    module_info=new_section.module_info,
                                    comment=new_section.comment,
                                    helptext=new_section.helptext,
                                    content_before_plot=new_section.content_before_plot,
                                    content=merged_content,
                                    print_section=new_section.print_section,
                                    plot_anchor=merged_plot_anchor,
                                    ai_summary=new_section.ai_summary,
                                    status_bar_html=new_section.status_bar_html,
                                    alerts=new_section.alerts,
                                )
                                merged_sections.append(merged_section)
                            else:
                                # Both sections are empty - use new section as default
                                merged_sections.append(new_section)
                        elif section_anchor in existing_sections:
                            # Only in existing module
                            merged_sections.append(existing_sections[section_anchor])
                        else:
                            # Only in new module
                            merged_sections.append(new_sections[section_anchor])

                    mod.sections = merged_sections
                    log.debug(f'Updating module "{existing_mod.name}" with data from parquet')
                    report.modules.remove(existing_mod)
                else:
                    log.debug(f"Loading module {mod.name} from parquet")

                try:
                    restore_sequence_content(mod)
                except Exception as e:
                    log.error(f"Error restoring FastQC sequence content from {path}: {e}")
                    if config.strict:
                        raise
                report.modules.append(mod)

        # Load global software versions data
        if "software_versions" in metadata:
            software_versions_data = metadata["software_versions"]
            for group, group_versions in software_versions_data.items():
                for software_name, versions_list in group_versions.items():
                    self.collected_software_versions.setdefault((group, software_name), []).extend(versions_list)

        for group, tools in metadata.get("software_versions_metadata", {}).items():
            for tool, meta in tools.items():
                report.software_versions_metadata[group][tool] = SoftwareVersionMetadata(**meta)

        for section_key, module_anchor in metadata.get("general_stats_modules", {}).items():
            report.general_stats_modules.setdefault(section_key, module_anchor)

        # Set creation date
        if "creation_date" in metadata:
            try:
                # Convert the datetime to a Python datetime object
                if isinstance(metadata["creation_date"], datetime):
                    creation_date = metadata["creation_date"]
                else:
                    creation_date_str = str(metadata["creation_date"])
                    # Use standard Python datetime parsing
                    creation_date = datetime.fromisoformat(creation_date_str.replace("Z", "+00:00"))
                report.creation_date = _as_utc(creation_date)
            except ValueError as e:
                log.error(f"Could not parse creation date: {metadata['creation_date']}, error: {e}")

    def _add_plot_input(self, anchor: Anchor, plot_input: NormalizedPlotInputData) -> None:
        """
        Add plot inputs, to merge with those of the same anchor from other files once all files are loaded
        """
        log.debug(f"Loading plot input data for {anchor}, type: {plot_input.__class__.__name__}")
        if anchor not in self.plot_inputs:
            self.plot_inputs[anchor] = [report.plot_input_data[anchor]] if anchor in report.plot_input_data else []
        self.plot_inputs[anchor].append(plot_input)

    def _merge_plot_inputs(self) -> None:
        """Merge each anchor's plot inputs oldest first, so the newest run's samples win"""
        for anchor, plot_inputs in self.plot_inputs.items():
            plot_inputs.sort(key=lambda p: _as_utc(p.creation_date))
            report.plot_input_data[anchor] = reduce(lambda old, new: old.__class__.merge(old, new), plot_inputs)

    def _merge_raw(self) -> None:
        """Merge raw data oldest run first, like plot inputs"""
        by_key = {key: [loaded] for key, loaded in report.loaded_raw_data.items()}
        for date, raw in self.raw_by_run:
            for record in raw:
                by_key.setdefault((record.id, record.section), []).append((date, record))
        for key, records in by_key.items():
            records.sort(key=lambda r: r[0])
            report.loaded_raw_data[key] = (records[-1][0], reduce(data_export.merge_raw, (r for _, r in records)))

    def _process_collected_software_versions(self):
        """
        Process collected software versions: parse, deduplicate, sort, and add to report.software_versions
        """
        for (group, software_name), version_strings in self.collected_software_versions.items():
            if version_strings:
                # Parse versions and create tuples of (Version object, version string)
                ver_and_verstr = []
                for version_str in version_strings:
                    # Split comma-separated versions (in case they're combined)
                    individual_versions = [v.strip() for v in version_str.split(",") if v.strip()]
                    for individual_version in individual_versions:
                        ver_and_verstr.append((parse_version(individual_version), individual_version))

                # Remove duplicates by converting to set and back to list
                ver_and_verstr = list(set(ver_and_verstr))

                # Sort versions using MultiQC's sorting logic
                sorted_versions = sort_versions(ver_and_verstr)

                final_versions = [version_str for _, version_str in sorted_versions]
                report.software_versions[group][software_name].extend(final_versions)

                log.debug(f"Processed {len(final_versions)} versions for {software_name}: {', '.join(final_versions)}")

    def _create_plot_objects(self):
        """
        Create plot objects from all loaded plot input data.

        This is called once after all parquet files have been loaded and merged,
        rather than creating plot objects after each file. This avoids expensive
        repeated calls to save_to_parquet() during the merge process.
        """
        for anchor, plot_input in report.plot_input_data.items():
            try:
                plot = create_plot_from_input_data(plot_input)
                if plot is not None:
                    report.plot_by_id[anchor] = plot
                    log.debug(f"Created plot object for {anchor}")
            except Exception as e:
                log.error(f"Error creating plot object for {anchor}: {e}")
                if config.strict:
                    raise
