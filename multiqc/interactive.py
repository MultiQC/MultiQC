"""
This module provides functions useful to interact with MultiQC in an interactive
Python environment, such as Jupyter notebooks.
"""

import logging
import uuid
from collections import defaultdict
from collections.abc import Sequence
from pathlib import Path

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule
from multiqc.core.exceptions import NoAnalysisFound, RunError
from multiqc.core.exec_modules import exec_modules
from multiqc.core.file_search import file_search
from multiqc.core.order_modules_and_sections import order_modules_and_sections
from multiqc.core.update_config import ClConfig, update_config
from multiqc.core.version_check import check_version
from multiqc.core.write_results import write_results
from multiqc.plots.bargraph import BarPlot
from multiqc.plots.box import BoxPlot
from multiqc.plots.heatmap import HeatmapPlot
from multiqc.plots.linegraph import LinePlot
from multiqc.plots.plot import Plot, PlotType
from multiqc.plots.scatter import ScatterPlot
from multiqc.plots.violin import ViolinPlot
from multiqc.types import Anchor, ModuleId

logger = logging.getLogger("multiqc")


def parse_logs(
    *analysis_dir: str | Path | list[str | Path],
    verbose: bool | None = None,
    file_list: bool | None = None,
    prepend_dirs: bool | None = None,
    dirs_depth: int | None = None,
    fn_clean_sample_names: bool | None = None,
    require_logs: bool | None = None,
    use_filename_as_sample_name: bool | None = None,
    strict: bool | None = None,
    quiet: bool | None = None,
    no_ansi: bool | None = None,
    profile_runtime: bool | None = None,
    no_version_check: bool | None = None,
    ignore: Sequence[str] = (),
    ignore_samples: Sequence[str] = (),
    run_modules: Sequence[str] = (),
    exclude_modules: Sequence[str] = (),
    config_files: Sequence[str | Path] = (),
    module_order: Sequence[str | dict] = (),
    extra_fn_clean_exts: Sequence = (),
    extra_fn_clean_trim: Sequence = (),
    preserve_module_raw_data: bool = True,
):
    """
    Find files that MultiQC recognizes in `analysis_dir` and parse them, without generating a report.
    Data can be accessed with other methods: `list_modules`, `show_plot`, `get_summarized_data`, etc.

    @param analysis_dir: Paths to search for files to parse
    @param verbose: Print more information to the console
    @param file_list: Supply a file containing a list of file paths to be searched, one per row
    @param prepend_dirs: Prepend directory to sample names
    @param dirs_depth: Prepend n directories to sample names. Negative number to take from start of path
    @param fn_clean_sample_names: Do not clean the sample names (leave as full file name)
    @param require_logs: Require all explicitly requested modules to have log files. If not, MultiQC will exit with
    an error
    @param use_filename_as_sample_name: Use the log filename as the sample name
    @param strict: Don't catch exceptions, run additional code checks to help development
    @param quiet: Only show log warnings
    @param no_ansi: Disable coloured log output
    @param profile_runtime: Add analysis of how long MultiQC takes to run to the report
    @param no_version_check: Disable checking the latest MultiQC version on the server
    @param ignore: Ignore analysis files
    @param ignore_samples: Ignore sample names
    @param run_modules: Use only this module. Can specify multiple times
    @param exclude_modules: Do not use this module. Can specify multiple times
    @param config_files: Specific config file to load, after those in MultiQC dir / home dir / working dir
    @param module_order: Names of modules in order of precedence to show in report
    @param extra_fn_clean_exts: Extra file extensions to clean from sample names
    @param extra_fn_clean_trim: Extra strings to clean from sample names
    @param preserve_module_raw_data: Preserve raw data from modules in the report - besides plots. Useful to use
     later interactively. Defaults to `True`. Set to `False` to save memory.
    """
    assert isinstance(analysis_dir, tuple)
    if len(analysis_dir) == 1 and isinstance(analysis_dir[0], list):
        analysis_dir = tuple(analysis_dir[0])
    if not all(isinstance(d, (str, Path)) for d in analysis_dir):
        raise ValueError(
            "Path arguments should be path-like, strings, or list of path-like or strings, got:", analysis_dir
        )

    update_config(*analysis_dir, cfg=ClConfig(**{k: v for k, v in locals().items() if k != "analysis_dir"}))

    check_version(parse_logs.__name__)

    report.reset_file_search()
    try:
        searched_modules = file_search()
        exec_modules(searched_modules)
    except RunError as e:
        if e.message:
            logger.critical(e.message)
    except NoAnalysisFound as e:
        logger.warning(e)


def list_data_sources() -> list[str]:
    """
    Return a list of the data sources that have been loaded.

    @return: List of data sources paths from loaded modules
    """
    file_list: list[str] = []
    for sections in report.data_sources.values():
        for sources in sections.values():
            file_list.extend(sources.values())
    return file_list


def list_modules() -> list[str]:
    """
    Return a list of the modules that have been loaded, in order according to config.

    @return: List of loaded module names
    """
    return [m.anchor for m in report.modules]


def list_samples() -> list[str]:
    """
    Return a list of the samples that have been loaded.

    @return: List of sample names from loaded modules
    """
    samples = set()

    for plot in report.plot_by_id.values():
        if isinstance(plot, Plot):
            for ds in plot.datasets:
                samples |= set(ds.sample_names())

    # Also add samples from report.plot_data
    for plot_dump in report.plot_data.values():
        if isinstance(plot_dump, dict):
            for ds in plot_dump.get("datasets", []):
                samples |= set(ds.get("all_samples", []))

    # And from general_stats_data
    for rows_by_group in report.general_stats_data.values():
        for rows in rows_by_group.values():
            for row in rows:
                samples.add(row.sample)

    return sorted(samples)


def list_plots() -> dict:
    """
    Return plot names that have been loaded, indexed by module and section.

    @return: Dict of plot names indexed by module and section
    """

    result: dict[ModuleId, list] = {}
    for module in report.modules:
        result[module.id] = []
        for section in module.sections:
            if not section.plot_anchor:
                continue
            section_id = section.name or section.anchor
            plot_anchor = section.plot_anchor
            if plot_anchor not in report.plot_by_id:
                raise ValueError(f'CRITICAL: Plot "{plot_anchor}" not found in report.plot_by_id')
            plot = report.plot_by_id[plot_anchor]
            if isinstance(plot, Plot):
                if len(plot.datasets) == 1:
                    result[module.id].append(section_id)
                if len(plot.datasets) > 1:
                    result[module.id].append({section_id: [d.label for d in plot.datasets]})

    return result


def get_plot(
    module: str,
    section: str,
) -> Plot | str | None:
    """
    Get plot Object by module name and section ID.

    @param module: Module name or anchor
    @param section: Section name or anchor
    """
    mod = next((m for m in report.modules if m.name.lower() == module.lower() or m.anchor == module), None)
    if not mod:
        raise ValueError(f'Module "{module}" is not found. Use multiqc.list_modules() to list available modules')

    sec = next((s for s in mod.sections if (s.name and s.name.lower() == section.lower()) or s.anchor == section), None)
    if not sec:
        raise ValueError(f'Section "{section}" is not found in module "{module}"')

    if sec.plot_anchor is None:
        raise ValueError(f"Section {section} doesn't contain a Plot object")

    return report.plot_by_id[sec.plot_anchor]


def _load_plot(dump: dict) -> Plot:
    """
    Load a plot and datasets from a JSON dump.
    """

    plot_type = PlotType(dump["plot_type"])
    if plot_type == PlotType.LINE:
        return LinePlot(**dump)
    elif plot_type == PlotType.BAR:
        return BarPlot(**dump)
    elif plot_type == PlotType.BOX:
        return BoxPlot(**dump)
    elif plot_type == PlotType.SCATTER:
        return ScatterPlot(**dump)
    elif plot_type == PlotType.HEATMAP:
        return HeatmapPlot(**dump)
    elif plot_type == PlotType.VIOLIN:
        return ViolinPlot(**dump)
    else:
        raise ValueError(f"Plot type {plot_type} is unknown or unsupported")


def get_general_stats_data(sample: str | None = None) -> dict:
    """
    Return parsed general stats data, indexed by sample, then by data key. If sample is specified,
    return only data for that sample.

    Grouped samples (e.g. from `table_sample_merge`) return both the merged group row and each
    member row as separate top-level keys, so summing across all keys counts grouped values twice.

    @param sample: Sample name
    @return: Dict of general stats data indexed by sample and data key
    """

    data: dict[str, dict] = defaultdict(dict)
    for section_key, rows_by_group in report.general_stats_data.items():
        header = report.general_stats_headers[section_key]
        for rows in rows_by_group.values():
            for row in rows:
                if sample and row.sample != sample:
                    continue
                for key, val in row.data.items():
                    if key in header:
                        data[row.sample][f"{header[key].get('namespace', '')}.{key}"] = val
    if sample:
        if not data:
            return {}
        return data[sample]

    return data


def get_module_data(
    module: str | None = None,
    sample: str | None = None,
    key: str | None = None,
) -> dict:
    """
    Return parsed module data, indexed (if available) by data key, then by sample. Module is either
    the module name, or the anchor.

    Takes data from report.saved_raw_data, which populated by self.write_data_file() calls in modules.
    This data is not necessarily normalized, e.g. numbers can be strings or numbers, depends on
    individual module behaviour.

    @param module: Module name or anchor
    @param sample: Sample name
    @param key: Data key
    @return: Dict of module data indexed by sample and data key
    """

    if sample and sample not in list_samples():
        raise ValueError(f"Sample '{sample}' is not found. Use multiqc.list_samples() to list available samples")

    mod = None
    if module:
        mod = next((m for m in report.modules if m.name.lower() == module.lower() or m.anchor == module), None)
        if not mod:
            raise ValueError(f'Module "{module}" is not found. Use multiqc.list_modules() to list available modules')

    data_by_module: dict[str, dict] = {}
    for m in report.modules:
        if mod is not None and m is not mod:
            continue

        if m.saved_raw_data is None:
            raise ValueError(
                f"`'{m.name}' raw module data is not available - set `parse_logs(preserve_module_raw_data=True)` to preserve it"
            )

        data_by_key: dict[str, dict] = m.saved_raw_data
        if sample:
            data_by_key = {data_key: data_by_sample.get(sample, {}) for data_key, data_by_sample in data_by_key.items()}
        if key:
            if module and key not in m.saved_raw_data:
                raise ValueError(f"Key '{key}' is not found in module '{module}'")
            data_by_key = {k: v for k, v in data_by_key.items() if k == key}
        elif len(data_by_key) == 1:  # only one key, flatten
            data_by_key = data_by_key[next(iter(data_by_key.keys()))]

        data_by_module[m.anchor] = data_by_key

    if mod is not None:
        return data_by_module[mod.anchor]

    return data_by_module


def reset():
    """
    Reset the report to start fresh. Drops all previously parsed data.
    """

    config.reset()
    report.reset()


def add_custom_content_section(
    name,
    anchor,
    description="",
    content_before_plot="",
    plot: Plot | str | None = None,
    content="",
    comment="",
    helptext="",
):
    """
    Add a custom content section to the report. This can be used to add a custom table or other content.

    @param name: Desired section name
    @param anchor: Desired section anchor (should be unique in the session)
    @param description: Section text description
    @param content_before_plot: Content to show before the plot
    @param plot: Plot object or plot ID to show
    @param content: Content to show after the plot
    @param comment: Comment to show in the report
    @param helptext: Longer help text to show in the report, will be hidden by default, and expandable by user
    """

    module = BaseMultiqcModule(
        name=name,
        anchor=Anchor(f"{anchor}-module"),
        info=description,
        comment=comment,
    )
    module.origin = "multiqc"
    module.custom_content = True
    module.add_section(
        name=name,
        anchor=Anchor(anchor),
        description=description,
        helptext=helptext,
        content_before_plot=content_before_plot,
        plot=plot,
        content=content,
        comment=comment,
    )
    report.modules.append(module)


def write_report(
    title: str | None = None,
    report_comment: str | None = None,
    template: str | None = None,
    output_dir: str | Path | None = None,
    filename: str | None = None,
    make_data_dir: bool | None = None,
    data_format: str | None = None,
    zip_data_dir: bool | None = None,
    force: bool | None = None,
    overwrite: bool | None = None,
    make_report: bool | None = None,
    export_plots: bool | None = None,
    plots_force_flat: bool | None = None,
    plots_force_interactive: bool | None = None,
    strict: bool | None = None,
    development: bool | None = None,
    make_pdf: bool | None = None,
    no_megaqc_upload: bool | None = None,
    quiet: bool | None = None,
    verbose: bool | None = None,
    no_ansi: bool | None = None,
    profile_runtime: bool | None = None,
    no_version_check: bool | None = None,
    run_modules: Sequence[str] = (),
    exclude_modules: Sequence[str] = (),
    config_files: Sequence[str | Path] = (),
    custom_css_files: Sequence[str] = (),
    module_order: Sequence[str | dict] = (),
    clean_up=True,
    return_html: bool = False,
) -> str | None:
    """
    Render HTML from parsed module data, and write a report and data files to disk.

    @param title: Report title. Printed as page header, used for filename if not otherwise specified
    @param report_comment: Custom comment, will be printed at the top of the report
    @param template: Report template to use
    @param output_dir: Create report in the specified output directory
    @param filename: Report filename. Use 'stdout' to print to standard out
    @param make_data_dir: Force the parsed data directory to be created
    @param data_format: Output parsed data in a different format
    @param zip_data_dir: Compress the data directory
    @param force: Overwrite existing report and data directory
    @param overwrite: Same as force
    @param make_report: Generate the report HTML. Defaults to `True`, set to `False` to only export data and plots
    @param export_plots: Export plots as static images in addition to the report
    @param plots_force_flat: Use only flat plots (static images)
    @param plots_force_interactive: Use only interactive plots (in-browser Javascript)
    @param strict: Don't catch exceptions, run additional code checks to help development
    @param development: Development mode. Do not inline JS and CSS, export uncompressed plot data
    @param make_pdf: Create PDF report. Requires Pandoc to be installed
    @param no_megaqc_upload: Don't upload generated report to MegaQC, even if MegaQC options are found
    @param quiet: Only show log warnings
    @param verbose: Print more information to the console
    @param no_ansi: Disable coloured log output
    @param profile_runtime: Add analysis of how long MultiQC takes to run to the report
    @param no_version_check: Disable checking the latest MultiQC version on the server
    @param run_modules: Use only these modules
    @param exclude_modules: Do not use these modules
    @param config_files: Specific config file to load, after those in MultiQC dir / home dir / working dir
    @param custom_css_files: Custom CSS files to include in the report
    @param module_order: Names of modules in order of precedence to show in report
    @param clean_up: Clean up temp files after writing the report
    @param return_html: If True, return the HTML report content as a string instead of writing to file

    Returns:
        Optional[str]: HTML content if return_html=True, otherwise None
    """

    if force is None and overwrite is not None:
        force = overwrite
    params = locals()
    del params["overwrite"]
    del params["clean_up"]
    del params["return_html"]  # Don't pass return_html to config
    update_config(cfg=ClConfig(**params))

    check_version(write_report.__name__)

    # Browser autosave and AI caches key on this, so each written report needs its own
    report.report_uuid = str(uuid.uuid4())

    html_content = None
    try:
        order_modules_and_sections()

        html_content = write_results(return_html=return_html)

    except NoAnalysisFound:
        logger.warning("No analysis results found to make a report")

    except RunError as e:
        if e.message:
            logger.critical(e.message)

    finally:
        # Clean up temporary directory, reset logger file handler
        if clean_up:
            report.reset_tmp_dir()

    return html_content if return_html else None


def load_config(config_file: str | Path):
    """
    Load config on top of the current config from a MultiQC config file.

    @param config_file: Path to the config file
    """

    update_config()

    path = Path(config_file)
    if not path.exists():
        raise ValueError(f"Config file '{config_file}' not found")

    config.load_config_file(config_file, is_explicit_config=True)
