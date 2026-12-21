"""
JSON Schema for MultiQC config validation.
Generated from the config defaults and type hints.
"""

from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator


class SearchPattern(BaseModel):
    """Search pattern configuration for finding tool outputs"""

    model_config = ConfigDict(extra="forbid")

    fn: str | None = Field(None, description="Filename pattern to match")
    fn_re: str | None = Field(None, description="Filename regex pattern to match")
    contents: str | list[str] | None = Field(None, description="File contents to match")
    contents_re: str | list[str] | None = Field(None, description="File contents regex pattern to match")
    num_lines: int | None = Field(None, description="Number of lines to search")
    shared: bool = Field(False, description="Allow file to be processed by multiple search patterns")
    skip: bool = Field(False, description="Skip this search pattern")
    max_filesize: int | None = Field(None, description="Maximum file size to process")
    exclude_fn: str | list[str] | None = Field(None, description="Exclude files matching this pattern")
    exclude_fn_re: str | list[str] | None = Field(None, description="Exclude files matching this regex pattern")
    exclude_contents: str | list[str] | None = Field(None, description="Exclude files containing this content")
    exclude_contents_re: str | list[str] | None = Field(None, description="Exclude files containing this regex content")


class CleanPattern(BaseModel):
    """Pattern for cleaning sample names"""

    model_config = ConfigDict(extra="forbid")

    type: Literal["truncate", "remove", "regex", "regex_keep"] = Field(
        "truncate", description="Type of pattern matching to use"
    )
    pattern: str = Field(..., description="Pattern to match")
    module: str | list[str] | None = Field(None, description="Module(s) to apply this pattern to")


class CondFormattingRule(BaseModel):
    """One conditional-formatting comparison for a table cell.

    A rule is a dict with exactly one operator key and its comparison value.
    Evaluated in ``multiqc/plots/table_object.py``. String operators are
    case-insensitive substring/equality checks; numeric operators cast both
    sides via ``float()`` and silently skip on a parse error.
    """

    model_config = ConfigDict(extra="forbid")

    s_eq: str | None = Field(None, description="Case-insensitive string equality")
    s_ne: str | None = Field(None, description="Case-insensitive string inequality")
    s_contains: str | None = Field(None, description="Case-insensitive substring match")
    eq: float | int | None = Field(None, description="Numeric equality")
    ne: float | int | None = Field(None, description="Numeric inequality")
    gt: float | int | None = Field(None, description="Strictly greater than")
    lt: float | int | None = Field(None, description="Strictly less than")
    ge: float | int | None = Field(None, description="Greater than or equal to")
    le: float | int | None = Field(None, description="Less than or equal to")

    @model_validator(mode="after")
    def _require_at_least_one_operator(self) -> "CondFormattingRule":
        ops = tuple(type(self).model_fields)
        if not any(getattr(self, op) is not None for op in ops):
            raise ValueError(f"Conditional-formatting rule needs at least one operator (one of: {', '.join(ops)}).")
        return self


class ModuleOverride(BaseModel):
    """Per-module override values used inside ``module_order`` / ``top_modules`` entries.

    The keys are exactly those read off ``self.mod_cust_config`` in
    ``multiqc/base_module.py``: name, anchor, info, comment, extra, href, doi,
    path_filters, path_filters_exclude, generalstats, custom_config. Nothing
    else is consumed (no iteration over the dict, no splat, no plugin hook),
    so ``extra="forbid"`` is safe and surfaces typos like ``path_filter``.
    """

    model_config = ConfigDict(extra="forbid")

    name: str | None = Field(None, description="Display name for this module run")
    anchor: str | None = Field(None, description="HTML/section anchor for this module run")
    info: str | None = Field(None, description="Intro text rendered as markdown under the section heading")
    comment: str | None = Field(None, description="Comment text rendered as markdown under the heading")
    extra: str | None = Field(None, description="Extra HTML appended after the intro")
    href: str | list[str] | None = Field(None, description="Tool homepage URL, or list of URLs")
    doi: str | list[str] | None = Field(None, description="DOI or list of DOIs")
    path_filters: str | list[str] | None = Field(
        None, description="Glob patterns restricting which files this module run sees"
    )
    path_filters_exclude: str | list[str] | None = Field(
        None, description="Glob patterns excluding files from this module run"
    )
    generalstats: bool | None = Field(None, description="Set to false to suppress this module's general-stats columns")
    custom_config: dict[str, Any] | None = Field(
        None, description="Module-specific config values merged into config.<module_id>"
    )


class SectionOrderOverride(BaseModel):
    """Override dict accepted as a ``report_section_order`` value.

    All three keys are independent and may be combined. ``order`` is an integer
    (default scheme starts at 10, increments by 10; lower numbers float to the
    bottom). ``before`` / ``after`` reference another section/module/anchor ID
    by string. Unknown IDs are silently skipped at runtime.
    """

    model_config = ConfigDict(extra="forbid")

    order: int | None = Field(None, description="Explicit numeric order")
    before: str | None = Field(None, description="Section/module/anchor ID to position this entry before")
    after: str | None = Field(None, description="Section/module/anchor ID to position this entry after")


class GeneralStatsColumnConfig(BaseModel):
    """Configuration for a general stats column"""

    title: str | None = Field(None, description="Column title")
    description: str | None = Field(None, description="Column description")
    namespace: str | None = Field(None, description="Column namespace")
    scale: str | None = Field(None, description="Color scale")
    format: str | None = Field(None, description="Number format")
    min: float | None = Field(None, description="Minimum value")
    max: float | None = Field(None, description="Maximum value")
    ceiling: float | None = Field(None, description="Ceiling value")
    floor: float | None = Field(None, description="Floor value")
    shared_key: str | None = Field(None, description="Shared key name")
    hidden: bool | None = Field(None, description="Whether column is hidden by default")
    placement: float | None = Field(None, description="Column placement order")


class GeneralStatsModuleConfig(BaseModel):
    """Configuration for a module's general stats columns"""

    model_config = ConfigDict(extra="forbid")

    columns: dict[str, GeneralStatsColumnConfig] = Field(
        default_factory=dict, description="Columns to show in general stats table. Keys are column IDs."
    )


AiProviderLiteral = Literal["seqera", "openai", "anthropic", "aws_bedrock", "custom"]

_current_section: ContextVar[str | None] = ContextVar("_current_section", default=None)
_current_group: ContextVar[str | None] = ContextVar("_current_group", default=None)


@contextmanager
def section(name: str) -> Iterator[None]:
    """Group fields by section inside the MultiQCConfig class body.

    Used as a ``with`` block; every ``cfg()`` call inside inherits ``section=name``
    automatically. Nested blocks override outer ones. An explicit ``section=``
    on a ``cfg()`` call still wins. Python's ``with`` does not introduce a new
    scope, so annotations inside the block still land in the class's
    ``__annotations__`` in source order. Section display order in the docs and
    wizard follows the order in which each section name first appears below.
    """
    section_token = _current_section.set(name)
    # Entering a new section clears any group tag so sibling blocks can't leak.
    group_token = _current_group.set(None)
    try:
        yield
    finally:
        _current_group.reset(group_token)
        _current_section.reset(section_token)


@contextmanager
def group(name: str) -> Iterator[None]:
    """Second-level grouping inside a ``with section(...)`` block.

    Members of a ``group()`` cluster under a subheading in the rendered docs
    and the wizard. Every field must belong to a group; ``cfg()`` raises at
    import time otherwise. Group members must be contiguous in source order
    so the docs/wizard don't emit the group heading twice.
    """
    if _current_section.get() is None:
        raise RuntimeError('group("...") must be used inside `with section("..."):`.')
    token = _current_group.set(name)
    try:
        yield
    finally:
        _current_group.reset(token)


def cfg(
    description: str,
    *,
    section: str | None = None,
    group: str | None = None,
    multiline: bool = False,
    default: Any = None,
    default_factory: Any = None,
    **kwargs: Any,
) -> Any:
    """Wrapper around ``Field`` that tags each option with a section and a group.

    ``section`` and ``group`` are usually inherited from enclosing
    ``with section(...)`` / ``with group(...)`` blocks; pass them explicitly
    to override or for a one-off field outside any block. Both are required:
    every config option must live inside a group so the rendered docs and
    wizard stay visually consistent. ``multiline=True`` renders string fields
    as a textarea instead of a single-line input, use for prose fields like
    descriptions and prompts. All flags end up in the JSON schema under
    ``json_schema_extra`` and are read back by
    ``scripts/_config_schema_loader.py``. Any other ``Field`` kwargs
    (``examples``, validators, ``deprecated``) pass straight through via
    ``**kwargs`` - Pydantic surfaces ``deprecated`` as ``"deprecated": true``
    in the JSON schema, which the wizard's Validate YAML view picks up.
    """
    if section is None:
        section = _current_section.get()
    if section is None:
        raise ValueError('cfg() needs a section. Wrap the field in `with section("..."):` or pass section= explicitly.')
    if group is None:
        group = _current_group.get()
    if group is None:
        raise ValueError(
            'cfg() needs a group. Wrap the field in `with group("..."):` inside the section, '
            "or pass group= explicitly. Every config option must belong to a group."
        )
    extra: dict[str, Any] = {"section": section, "group": group}
    if multiline:
        extra["multiline"] = True
    if default_factory is not None:
        return Field(default_factory=default_factory, description=description, json_schema_extra=extra, **kwargs)
    return Field(default, description=description, json_schema_extra=extra, **kwargs)


class MultiQCConfig(BaseModel):
    """Schema for MultiQC config validation"""

    with section("Report Meta"):
        with group("Header text"):
            title: str | None = cfg("Title shown at the top of the report and used in the page title.")
            subtitle: str | None = cfg("Subtitle shown under the report title. Plain text only.")
            intro_text: str | None = cfg(
                "Paragraph shown under the title. Useful for adding context about the analysis.",
                multiline=True,
            )
            report_comment: str | None = cfg(
                "Free-text comment shown at the top of the report. HTML is allowed.",
                multiline=True,
                examples=["This report was generated from the RNA-seq pipeline on 2024-08-21."],
            )
            report_header_info: list[dict[str, str]] | None = cfg(
                (
                    "Extra key/value pairs shown in the report header, eg. contact name, run ID, pipeline version. "
                    "Each list item is a single-key dictionary."
                ),
                examples=[
                    [
                        {"Contact E-mail": "phil.ewels@seqera.io"},
                        {"Application Type": "RNA-seq"},
                        {"Project Type": "Application"},
                        {"Sequencing Platform": "HiSeq 2500 High Output V4"},
                    ]
                ],
            )
        with group("Report generation info"):
            show_analysis_paths: bool | None = cfg(
                "Show the absolute paths of analysed directories in the report header."
            )
            show_analysis_time: bool | None = cfg("Show the date and time the report was generated in the header.")

    with section("Report Appearance"):
        with group("Template"):
            template: str | None = cfg(
                "Name of the report template. Built-in templates: default, original, simple, sections, gathered, geo, disco. "
                "Plugin packages can register additional templates via the `multiqc.templates.v1` entry point.",
                examples=["default"],
            )
            template_dark_mode: bool | None = cfg(
                "Enable the dark mode toggle in the report template.",
            )
            simple_output: bool | None = cfg(
                "Render a minimal HTML report without the toolbox or interactive widgets. Useful for very large reports."
            )
        with group("Logo"):
            custom_logo: str | None = cfg(
                "Path to an image to show at the top of the report, replacing the MultiQC logo.",
                examples=["/path/to/logo.png", "./assets/logo.svg"],
            )
            custom_logo_dark: str | None = cfg(
                "Path to an alternative logo for dark mode. Falls back to custom_logo if unset.",
                examples=["./assets/logo_dark.svg"],
            )
            custom_logo_url: str | None = cfg(
                "URL the custom logo links to when clicked.",
                examples=["https://www.scilifelab.se"],
            )
            custom_logo_title: str | None = cfg(
                "Tooltip text shown when hovering over the custom logo.",
                examples=["Our institute name"],
            )
            custom_logo_width: int | None = cfg(
                "Logo width in pixels. Height scales proportionally.",
                examples=[200],
                gt=0,
            )
        with group("Branding"):
            custom_favicon: str | None = cfg(
                "Path to a custom favicon image to show in the browser tab.",
                examples=["/path/to/favicon.ico", "./assets/favicon.png"],
            )
            og_image: str | None = cfg(
                "Absolute URL of the image shown when a link to the report is shared in Slack, Teams, social "
                "media and so on. `{version}` is replaced with the MultiQC version. Set to `null` to leave it out.",
                examples=["https://example.com/qc-share-card.png"],
            )
            allow_search_indexing: bool | None = cfg(
                "Let search engines index the report. Off by default, as hosted reports often expose sample "
                "names and results.",
                examples=[True],
            )
            custom_css_files: list[str] | None = cfg(
                "Paths to additional CSS files to inline into the report. Useful for branding overrides.",
                examples=[["./assets/custom.css", "/path/to/branding.css"]],
            )

    with section("Report Contents"):
        with group("Custom content"):
            custom_content: dict[str, Any] | None = cfg(
                "Embed arbitrary plots, tables or text in the report. See the "
                "[Custom Content docs](https://docs.seqera.io/multiqc/custom_content) for the full structure.",
                examples=[
                    {
                        "order": ["my-section-id", "my-other-section-id"],
                        "data": {
                            "my-section-id": {
                                "id": "my-section-id",
                                "section_name": "My Custom Section",
                                "plot_type": "table",
                                "data": {"sample1": {"col1": 100}, "sample2": {"col1": 200}},
                            }
                        },
                    }
                ],
            )
            custom_content_modules: list[str] | None = cfg(
                "Extra module IDs whose output should be parsed as custom content.",
            )
            custom_data: dict[str, Any] | None = cfg(
                "Inline custom content data keyed by section ID. Companion to custom_content for users who prefer "
                "splitting the metadata and the data across two top-level keys.",
            )
        with group("Module ordering"):
            top_modules: list[str | dict[str, ModuleOverride]] | None = cfg(
                (
                    "Module IDs to render before module_order. Useful for pinning a module to the top "
                    "regardless of where it appears in module_order. Same shape as module_order entries."
                ),
                examples=[["fastqc", "cutadapt"]],
            )
            module_order: list[str | dict[str, ModuleOverride]] | None = cfg(
                (
                    "Order in which modules appear in the report. Each entry is either a module ID, "
                    "or a single-key dict mapping the ID to per-run overrides (eg. name, anchor, info, "
                    "path_filters, path_filters_exclude, generalstats, custom_config)."
                ),
                examples=[
                    [
                        "fastqc",
                        {"fastqc": {"name": "FastQC (trimmed)", "path_filters": ["*_trimmed*"]}},
                        {"fastqc": {"name": "FastQC (raw)", "generalstats": False}},
                        "cutadapt",
                    ]
                ],
            )
            run_modules: list[str] | None = cfg(
                "Module IDs to run. If set, only listed modules are processed (mirror of the --module CLI flag).",
                examples=[["fastqc", "cutadapt", "samtools"]],
            )
            exclude_modules: list[str] | None = cfg(
                "Module IDs to skip (mirror of the --exclude CLI flag).",
                examples=[["fastqc"]],
            )
            remove_sections: list[str] | None = cfg(
                "Module sections to hide. Use the section anchor as it appears in the URL.",
                examples=[["fastqc_overrepresented_sequences", "gatk-compare-overlap"]],
            )
            report_section_order: dict[str, Literal["remove"] | SectionOrderOverride] | None = cfg(
                (
                    "Reorder, group or hide report sections by ID. Values are either the literal "
                    "string 'remove' (drops the section) or a dict with any combination of "
                    "`order` (int), `before` (str) and `after` (str). See the "
                    "[customisation docs](https://docs.seqera.io/multiqc/reports/customisation#order-of-module-and-module-subsection-output) "
                    "for the full grammar."
                ),
                examples=[{"fastqc": {"order": -10}, "custom_content-my-section": {"before": "fastqc"}}],
            )
        with group("Section comments + indicators"):
            section_comments: dict[str, str] | None = cfg(
                "Markdown text shown under specific module sections. Keys are section anchors.",
                examples=[
                    {
                        "fastqc_overrepresented_sequences": "**This is** an important note about the overrepresented sequences.",
                        "samtools": "Reviewed by *Phil* on 2024-08-21.",
                    }
                ],
            )
            section_status_checks: dict[str, bool | dict[str, bool]] | None = cfg(
                (
                    "Enable or disable the green/yellow/red status indicators on report sections. "
                    "Top-level keys are module IDs, values are either a bool or a dict mapping section ID to bool."
                ),
                examples=[{"fastqc": True, "samtools": {"alignment_stats": False}}],
            )

    with section("Output Options"):
        with group("Report file"):
            force: bool | None = cfg("Overwrite existing output files without prompting.")
            output_fn_name: str | None = cfg("Filename for the generated HTML report. Defaults to multiqc_report.html.")
            make_report: bool | None = cfg(
                "Generate the HTML report. Set to false to only produce data files.",
            )
        with group("Data files"):
            make_data_dir: bool | None = cfg("Write parsed data as files alongside the report.")
            zip_data_dir: bool | None = cfg("Compress the data directory into a single .zip file.")
            data_dir_name: str | None = cfg(
                "Name of the directory written alongside the report holding parsed data. Defaults to multiqc_data."
            )
            data_format: Literal["tsv", "csv", "json", "yaml"] | None = cfg(
                "Format used when writing parsed data files.",
            )
            data_format_extensions: dict[str, str] | None = cfg(
                "Override the file extension used when writing each data format, eg. {tsv: txt} to write TSV as .txt.",
                examples=[{"tsv": "txt", "json": "json", "yaml": "yml"}],
            )
            parquet_format: Literal["long", "wide"] | None = cfg(
                (
                    "Parquet table layout. 'long' has one row per table cell (sample, metric, val_raw, val_mod, val_fmt), "
                    "easy to filter by metric. 'wide' uses one column per metric (prefixed with table name and namespace), "
                    "easier for analytics but can hit column limits or mixed-type issues."
                ),
            )
        with group("Data dump"):
            data_dump_file: bool | None = cfg(
                "Write the JSON data files chosen by data_json_versions. MultiQC can re-run from multiqc.jsonl.gz.",
            )
            data_dump_file_write_raw: bool | None = cfg(
                (
                    "Include the data that modules saved with write_data_file() in the JSON data files: "
                    "report_saved_raw_data in multiqc_data.json, and the 'raw' block in multiqc.jsonl.gz."
                ),
            )
            data_json_versions: list[Literal[1, 2]] | None = cfg(
                (
                    "Which JSON data files to write when data_dump_file is on. 1 is multiqc_data.json. "
                    "2 is the JSON v2 record stream, sent to the exporters in data_export_formats "
                    "(by default only multiqc.jsonl.gz, JSON Lines with a published schema)."
                ),
                examples=[[2]],
            )
            data_json_include: list[Literal["report", "tables", "plots", "raw"]] | None = cfg(
                (
                    "Blocks to write to multiqc.jsonl.gz. 'report' is the module and section content, "
                    "'tables' is every table, including general stats, with its column definitions. "
                    "'plots' is the input data of every other plot. "
                    "'raw' is the data each module saved with write_data_file(), left out when "
                    "data_dump_file_write_raw is false. Without 'report', 'tables' or 'plots', MultiQC "
                    "can't re-run from the file."
                ),
            )
            data_json_compress: bool | None = cfg(
                "Gzip the JSON Lines data file: multiqc.jsonl.gz if true, multiqc.jsonl if false.",
            )
            data_export_formats: list[str] | None = cfg(
                (
                    "Exporters that write the JSON v2 record stream, by their name in the "
                    "multiqc.data_exporters.v1 entry point group. 'jsonl' writes multiqc.jsonl.gz; plugins "
                    "can add others. Used only when data_json_versions includes 2."
                ),
                examples=[["jsonl", "sqlite"]],
            )
            run_external: dict[str, Any] | None = cfg(
                (
                    "Identifies the run of whatever launched MultiQC, such as a pipeline, as run.external in "
                    "multiqc.jsonl.gz. Known keys are run_id, run_name and pipeline; other keys are written as "
                    "given. The --external-run-id, --external-run-name and --external-pipeline flags set the "
                    "known keys."
                ),
                examples=[{"run_id": "a1b2c3d4", "run_name": "happy_turing", "pipeline": "nf-core/rnaseq"}],
            )
        with group("Plot export"):
            export_plots: bool | None = cfg(
                "Save each plot as a static image (formats set by export_plot_formats).",
            )
            export_plot_formats: list[Literal["png", "svg", "pdf"]] | None = cfg(
                "Image formats to export when export_plots is on.",
            )
            export_plots_timeout: int | None = cfg("Timeout for exporting each plot, in seconds.", gt=0)
            plots_dir_name: str | None = cfg(
                "Directory for exported plot images when export_plots is on. Defaults to multiqc_plots.",
            )
        with group("PDF"):
            make_pdf: bool | None = cfg(
                "Also generate a PDF version of the report. Requires Pandoc to be installed.",
            )
            pandoc_template: str | None = cfg(
                "Path to a Pandoc template used when exporting the report as PDF.",
            )

    with section("Sample Names"):
        with group("Prepend directory"):
            prepend_dirs: bool | None = cfg(
                "Prefix sample names with their parent directory. Useful when the same sample name occurs in multiple directories.",
            )
            prepend_dirs_depth: int | None = cfg(
                "How many parent directories to include. 0 means all the way to the root.",
            )
            prepend_dirs_sep: str | None = cfg(
                "String inserted between directory names and the sample name. Defaults to '|'.",
                examples=["_", " - "],
            )
        with group("Name cleaning"):
            fn_clean_sample_names: bool | None = cfg(
                "Apply the cleaning rules in fn_clean_exts and fn_clean_trim to sample names.",
            )
            extra_fn_clean_exts: list[str | CleanPattern] | None = cfg(
                "Extensions appended to the built-in list. Use to add custom suffixes without overriding defaults.",
                examples=[[".mySuffix", {"type": "remove", "pattern": "_tmp", "module": ["samtools"]}]],
            )
            extra_fn_clean_trim: list[str] | None = cfg(
                "Strings appended to the built-in trim list, without overriding defaults.",
                examples=[["sample_", "_processed"]],
            )
            fn_clean_exts: list[str | CleanPattern] | None = cfg(
                "Extensions stripped from sample names, eg. .gz, .fastq. Replaces the built-in list.",
                examples=[[".gz", ".fastq", ".bam", {"type": "regex", "pattern": r"_S\d+_L\d+"}]],
            )
            fn_clean_trim: list[str] | None = cfg(
                "Strings trimmed from the start or end of sample names. Replaces the built-in list.",
                examples=[["_R1", "_R2", "_001"]],
            )
            use_filename_as_sample_name: bool | list[str] | None = cfg(
                (
                    "Use the source filename as the sample name instead of any name parsed from the log. "
                    "Set to true for all modules, or to a list of module IDs / patterns to apply selectively."
                ),
                default=False,
            )
        with group("Ignore samples"):
            sample_names_ignore: list[str] | None = cfg(
                "Glob patterns. Matching samples are dropped from the report.",
                examples=[["*_temp", "control_*"]],
            )
            sample_names_ignore_re: list[str] | None = cfg(
                "Regex patterns. Matching samples are dropped from the report.",
                examples=[[r"^test_.*", r".*_neg_ctrl$"]],
            )
            sample_names_only_include: list[str] | None = cfg(
                "Glob patterns. If set, only matching samples are kept.",
                examples=[["RNA_*", "Sample_??"]],
            )
            sample_names_only_include_re: list[str] | None = cfg(
                "Regex patterns. If set, only matching samples are kept.",
                examples=[[r"^WGS_[0-9]+$"]],
            )
        with group("Rename and replace"):
            sample_names_rename: list[list[str]] | None = cfg(
                "Toolbox rename rows. Each entry is a list where the first element is the source "
                "sample name and each subsequent element is the rename for the corresponding "
                "button in `sample_names_rename_buttons` (so inner lists should have "
                "`1 + len(sample_names_rename_buttons)` elements).",
                examples=[
                    [
                        ["SMP001", "Patient_A"],
                        ["SMP002", "Patient_B"],
                        ["SMP003", "Patient_C"],
                    ]
                ],
            )
            sample_names_rename_buttons: list[str] | None = cfg(
                "Names of the toolbox buttons that switch between the rename groups defined in sample_names_rename.",
                examples=[["Sample ID", "Patient ID", "Lane"]],
            )
            sample_names_replace: dict[str, str] | None = cfg(
                "Substring replacements applied to every sample name. Keys are matched, values are replacements.",
                examples=[{"_001": "", "Sample_": "S"}],
            )
            sample_names_replace_complete: bool | None = cfg(
                "Replace the entire sample name when the key matches anywhere in it.",
            )
            sample_names_replace_exact: bool | None = cfg(
                "Only replace when the key matches the sample name exactly, not as a substring.",
            )
            sample_names_replace_regex: bool | None = cfg(
                "Treat keys in sample_names_replace as regex patterns.",
            )

    with section("File Discovery"):
        with group("Input source"):
            file_list: bool | None = cfg(
                "Treat the input path as a file containing a list of paths to scan, one per line.",
            )
            require_logs: bool | None = cfg(
                (
                    "Fail with an error if any module explicitly requested with `--module` has no log files found. "
                    "Off by default, so missing inputs are skipped silently."
                ),
            )
        with group("Size limits"):
            log_filesize_limit: int | None = cfg("Skip log files larger than this many bytes.", gt=0)
            filesearch_lines_limit: int | None = cfg("Stop reading a log file after this many lines.", gt=0)
        with group("Skip patterns"):
            ignore_symlinks: bool | None = cfg(
                "Skip symlinked files and directories during the file search.",
            )
            ignore_images: bool | None = cfg(
                "Skip image files (PNG/JPEG/etc.) to avoid wasting time opening them.",
            )
            fn_ignore_dirs: list[str] | None = cfg(
                "Glob patterns for directory names to skip entirely during the file search.",
                examples=[["work", ".nextflow", "*_logs"]],
            )
            fn_ignore_paths: list[str] | None = cfg(
                "Glob patterns for paths to skip during the file search.",
                examples=[["*/test_data/*", "*/.snakemake/*"]],
            )
            fn_ignore_files: list[str] | None = cfg(
                "Glob patterns for file names to skip during the file search.",
                examples=[["*.bai", "*.bak", "*.tmp"]],
            )
            filesearch_file_shared: list[str] | None = cfg(
                "Module IDs whose log files may be matched by multiple modules during the search.",
            )
        with group("Search patterns"):
            sp: dict[str, SearchPattern | list[SearchPattern]] | None = cfg(
                (
                    "Override or add to the built-in module search patterns. Top-level keys are "
                    "module IDs (eg. `fastqc`); values are a single `SearchPattern` dict or a list "
                    "of them. See the SearchPattern definition below for the accepted fields."
                ),
                examples=[
                    {
                        "fastqc/data": {"fn": "fastqc_data.txt"},
                        "fastqc/zip": {"fn": "*_fastqc.zip"},
                    }
                ],
            )

    with section("Plot Settings"):
        with group("Rendering mode"):
            plots_force_flat: bool | None = cfg(
                "Render plots as static images instead of interactive Plotly. Useful for very large reports.",
            )
            plots_force_interactive: bool | None = cfg(
                "Force interactive plots even when MultiQC would normally fall back to flat images.",
            )
            plots_flat_numseries: int | None = cfg(
                "If a plot has more than this many series, MultiQC switches it from interactive to flat image.",
                gt=0,
            )
            plots_defer_loading_numseries: int | None = cfg(
                "Plots with more than this many series start collapsed. The user clicks a button to render them.",
                gt=0,
            )
            num_datasets_plot_limit: int | None = cfg(
                "Deprecated. Use `plots_defer_loading_numseries` instead.",
                deprecated="Use `plots_defer_loading_numseries` instead.",
            )
        with group("Appearance"):
            plots_export_font_scale: float | None = cfg(
                "Multiplier applied to font sizes in exported plot images. Bump up for publication-quality output.",
                gt=0,
            )
            plot_font_family: str | None = cfg(
                "CSS font-family for plot text. Defaults to a system font stack.",
            )
            custom_plot_config: dict[str, Any] | None = cfg(
                "Override plot config options per plot. Top-level keys are plot IDs, values are option dicts.",
                examples=[
                    {
                        "fastqc_per_base_sequence_quality_plot": {
                            "title": "FastQC: Mean Quality Scores (custom)",
                            "yaxis": {"title": "Phred score"},
                        }
                    }
                ],
            )
            lineplot_number_of_points_to_hide_markers: int | None = cfg(
                "Hide individual data point markers in line plots once the total point count across samples exceeds this.",
            )
            barplot_legend_on_bottom: bool | None = cfg(
                "Place bar plot legends below the plot instead of to the side. Not recommended.",
            )
        with group("Boxplot and violin"):
            boxplot_boxpoints: Literal["outliers", "suspectedoutliers", "all", False] | None = cfg(
                "How boxplot data points are drawn. Use false to hide individual points.",
            )
            box_min_threshold_outliers: int | None = cfg(
                "When a boxplot has more samples than this, only outlier points are drawn.",
                gt=0,
            )
            box_min_threshold_no_points: int | None = cfg(
                "When a boxplot has more samples than this, no individual points are drawn.",
                gt=0,
            )
            violin_downsample_after: int | None = cfg(
                "Start downsampling violin plot data once the sample count exceeds this. Keeps rendering snappy.",
                gt=0,
            )
            violin_min_threshold_outliers: int | None = cfg(
                "When a violin plot has more samples than this, only outlier points are drawn.",
                gt=0,
            )
            violin_min_threshold_no_points: int | None = cfg(
                "When a violin plot has more samples than this, no individual points are drawn.",
                gt=0,
            )

    with section("Toolbox"):
        with group("Highlighting"):
            highlight_patterns: list[str] | None = cfg(
                "Substring (or regex) patterns. Matching samples are highlighted in plots and tables.",
                examples=[["control", "treated"]],
            )
            highlight_colors: list[str] | None = cfg(
                "CSS colour for each entry in highlight_patterns, in the same order. "
                "Accepts hex (`#377eb8`), named colours (`red`), or any CSS colour function "
                "(`rgb(...)`, `hsl(...)`).",
                examples=[["#377eb8", "#e41a1c"]],
            )
            highlight_regex: bool | None = cfg(
                "Treat highlight_patterns as regex instead of plain substring.",
            )
        with group("Show/hide buttons"):
            show_hide_buttons: list[str] | None = cfg(
                "Labels for the toolbox show/hide buttons. One per pattern set.",
                examples=[["Tumour samples", "Normal samples"]],
            )
            show_hide_patterns: list[str | list[str]] | None = cfg(
                "Patterns for each show/hide button. Each entry is a string or list of strings to match against sample names.",
                examples=[[["_T_", "_tumour_"], ["_N_", "_normal_"]]],
            )
            show_hide_mode: list[Literal["show", "hide", "show_re", "hide_re"]] | None = cfg(
                (
                    "Action for each show/hide button: 'show' (only show matches), 'hide' (hide matches), "
                    "or their `_re` variants which signal regex patterns (set by the TSV loader)."
                ),
                examples=[["show", "show"]],
            )
            show_hide_regex: list[str | bool] | None = cfg(
                "Whether each pattern set is treated as regex. List of bools aligned with show_hide_buttons.",
                examples=[[False, False]],
            )

    with section("Table Settings"):
        with group("General"):
            collapse_tables: bool | None = cfg(
                "Collapse module tables by default. Users click to expand.",
            )
            max_table_rows: int | None = cfg(
                "Tables larger than this many rows are rendered as a violin plot instead.",
                gt=0,
            )
            max_configurable_table_columns: int | None = cfg(
                "Cap on the number of columns the user can toggle in the table-configure toolbox.",
                gt=0,
            )
            decimalPoint_format: str = cfg(
                "Decimal-point character used in formatted numbers. Defaults to `.`",
                default=".",
                examples=[","],
            )
            thousandsSep_format: str = cfg(
                "Thousands separator used in formatted numbers. Defaults to a single space, "
                "which is rendered as a small non-breaking space.",
                default=" ",
                examples=[","],
            )
        with group("General Stats table"):
            general_stats_columns: dict[str, GeneralStatsModuleConfig] = cfg(
                "Per-module overrides for General Stats columns. Top-level keys are module IDs.",
                default_factory=dict,
                examples=[
                    {
                        "fastqc": {
                            "columns": {
                                "percent_duplicates": {
                                    "title": "% Dups",
                                    "min": 0,
                                    "max": 100,
                                    "scale": "RdYlGn-rev",
                                    "format": "{:,.1f}%",
                                }
                            }
                        }
                    }
                ],
            )
            general_stats_helptext: str | None = cfg(
                "Help text shown under the General Statistics heading at the top of the report.",
                multiline=True,
            )
            skip_generalstats: bool | None = cfg(
                "Hide the General Statistics table at the top of the report.",
            )
        with group("Column overrides"):
            table_columns_name: dict[str, str | dict[str, str]] | None = cfg(
                (
                    "Rename table columns. Top-level keys are module IDs, inner keys are column IDs, "
                    "values are the new display name."
                ),
                examples=[{"fastqc": {"percent_duplicates": "% Dups", "percent_gc": "% GC"}}],
            )
            table_columns_placement: dict[str, float | dict[str, float]] | None = cfg(
                (
                    "Reorder table columns. Top-level keys are module IDs mapping column IDs to float sort weights, "
                    "or column IDs mapping straight to a weight (lower is further left)."
                ),
                examples=[
                    {
                        "fastqc": {"percent_duplicates": 900, "percent_gc": 800, "total_sequences": 700},
                        "reads_mapped": 900,
                    }
                ],
            )
            table_columns_visible: dict[str, bool | dict[str, bool]] | None = cfg(
                (
                    "Hide or show specific columns. Top-level keys are module IDs, "
                    "values are either a bool (apply to all columns) or a dict mapping column ID to bool."
                ),
                examples=[
                    {
                        "fastqc": False,
                        "samtools": {"raw_total_sequences": True, "error_rate": False},
                    }
                ],
            )
            custom_table_header_config: dict[str, Any] | None = cfg(
                "Override table column config. Same shape as custom_plot_config but for table headers.",
                examples=[
                    {
                        "general_stats_table": {
                            "% Dups": {"min": 0, "max": 100, "format": "{:,.1f}%"},
                        }
                    }
                ],
            )
        with group("Conditional formatting"):
            table_cond_formatting_rules: dict[str, dict[str, list[CondFormattingRule]]] | None = cfg(
                (
                    "Conditional cell formatting. Nested dicts map table ID (or the literal 'all_columns') "
                    "to colour ID to a list of rules. Each rule has exactly one operator: string operators "
                    "(s_eq, s_ne, s_contains) compare case-insensitively; numeric operators (eq, ne, gt, lt, "
                    "ge, le) cast both sides to float. See the customisation docs for the full grammar."
                ),
                examples=[
                    {
                        "all_columns": {
                            "pass": [{"s_eq": "pass"}, {"s_eq": "ok"}],
                            "warn": [{"s_eq": "warn"}],
                            "fail": [{"s_eq": "fail"}],
                        },
                        "mqc-generalstats-percent_duplicates": {
                            "fail": [{"gt": 50}],
                            "warn": [{"gt": 20}],
                        },
                    }
                ],
            )
            table_cond_formatting_colours: list[dict[str, str]] | None = cfg(
                (
                    "Background colours referenced by table_cond_formatting_rules. "
                    "List of single-key dicts mapping a colour ID to a hex code."
                ),
                examples=[
                    [
                        {"pass": "#5cb85c"},
                        {"warn": "#f0ad4e"},
                        {"fail": "#d9534f"},
                    ]
                ],
            )
        with group("Row merging"):
            table_sample_merge: dict[str, str | CleanPattern | list[str | CleanPattern]] | None = cfg(
                (
                    "Group samples by merging rows of supporting modules' tables, by collapsing samples that match a pattern. "
                    "Keys are the merged group name; values are a clean-pattern entry (a string suffix, or a "
                    "{type, pattern} dict) or a list of such entries."
                ),
                examples=[
                    {
                        "R1": "_1",
                        "R2": "_2",
                    },
                    {
                        "R1": ["_R1", {"type": "regex", "pattern": "[_.-][rR]?1$"}],
                        "R2": ["_R2", {"type": "regex", "pattern": "[_.-][rR]?2$"}],
                    },
                ],
            )

    with section("Software Versions"), group("Software Versions"):
        software_versions: dict[str, str | list[str] | dict[str, str | list[str]]] | None = cfg(
            (
                "Manually specify software versions for the Software Versions section. "
                "Top-level keys are group or software names. Values are a single version string, "
                "a list of version strings, or a dict mapping software name to a version "
                "string or list of version strings (when the group contains multiple tools)."
            ),
            examples=[
                {"samtools": "1.20", "bwa": "0.7.17", "fastqc": "0.12.1"},
                {"quast": ["5.2.0", "5.1.0"]},
                {"samtools": {"samtools": "1.11", "htslib": "1.3"}},
            ],
        )
        versions_table_group_header: str | None = cfg(
            "Column header for the grouping column in the Software Versions table. Defaults to 'Group'.",
        )
        disable_version_detection: bool | None = cfg(
            "Skip parsing software versions from module log files.",
        )
        skip_versions_section: bool | None = cfg("Hide the Software Versions section.")

    with section("Read & Base Counts"):
        with group("Short reads"):
            read_count_multiplier: float | None = cfg(
                "Multiplier applied to read counts before display. Default 0.000001 shows reads in millions.",
                examples=[0.001],
                gt=0,
            )
            read_count_prefix: str | None = cfg(
                "Suffix shown after formatted read counts, eg. 'M' for millions.",
                examples=["K"],
            )
            read_count_desc: str | None = cfg(
                "Word used in plot/axis labels for read counts, eg. 'millions'.",
                examples=["thousands", "raw reads"],
            )
        with group("Long reads"):
            long_read_count_multiplier: float | None = cfg(
                "Multiplier for long-read counts. Default 0.001 shows counts in thousands.",
                examples=[0.000001],
                gt=0,
            )
            long_read_count_prefix: str | None = cfg(
                "Suffix shown after formatted long-read counts, eg. 'K' for thousands.",
                examples=["M"],
            )
            long_read_count_desc: str | None = cfg(
                "Word used in labels for long-read counts, eg. 'thousands'.",
                examples=["millions"],
            )
        with group("Bases"):
            base_count_multiplier: float | None = cfg(
                "Multiplier for base counts. Default 0.000001 shows bases in megabases.",
                examples=[0.001],
                gt=0,
            )
            base_count_prefix: str | None = cfg(
                "Suffix shown after formatted base counts, eg. 'Mb' for megabases.",
                examples=["Kb"],
            )
            base_count_desc: str | None = cfg(
                "Word used in labels for base counts, eg. 'megabases'.",
                examples=["kilobases"],
            )

    with section("AI Summary"):
        with group("On/off"):
            ai_summary: bool | None = cfg(
                "Generate a short AI-written summary at the top of the report.",
            )
            ai_summary_full: bool | None = cfg(
                "Also generate a longer per-section AI summary. Requires ai_summary to be on.",
            )
            no_ai: bool | None = cfg(
                "Disable AI summaries entirely. Overrides ai_summary and ai_summary_full.",
            )
        with group("Prompts"):
            ai_prompt_short: str | None = cfg(
                "Custom prompt prepended to the short AI summary request. Use to steer tone, length, or focus.",
                multiline=True,
                examples=["Write the summary in one short paragraph aimed at a lab head, no jargon."],
            )
            ai_prompt_full: str | None = cfg(
                "Custom prompt prepended to the full-section AI summary request.",
                multiline=True,
                examples=["Use bullet points and call out any sample that looks like an outlier."],
            )
        with group("Privacy"):
            ai_anonymize_samples: bool | None = cfg(
                "Replace sample names with placeholders before sending data to the AI provider.",
            )
        with group("Provider"):
            ai_provider: AiProviderLiteral | None = cfg(
                "AI provider used for summaries. One of seqera, openai, anthropic, aws_bedrock, custom.",
            )
            ai_model: str | None = cfg(
                (
                    "Model name. Defaults to claude-opus-5-5 for Anthropic and gpt-6.1-sol for OpenAI. "
                    "Required for aws_bedrock and custom."
                ),
                examples=["claude-opus-5-5", "gpt-6.1-sol"],
            )
            ai_custom_endpoint: str | None = cfg(
                (
                    "Full URL of the chat endpoint for the 'custom' provider: an OpenAI-compatible "
                    "chat completions endpoint, or a Claude-compatible messages endpoint with "
                    "ai_custom_api_style: anthropic."
                ),
                examples=["http://localhost:8000/v1/chat/completions", "https://llm-gateway.example.com/v1/messages"],
            )
            ai_custom_api_style: Literal["openai", "anthropic"] | None = cfg(
                (
                    "Request format of the custom endpoint: 'openai' (chat completions, the default) "
                    "or 'anthropic' (Claude messages API)."
                ),
            )
            ai_auth_type: Literal["bearer", "api-key"] | None = cfg(
                (
                    "Authentication scheme used by the custom endpoint. "
                    "'bearer' sends an Authorization header, 'api-key' sends an api-key header. "
                    "By default, OpenAI-style endpoints get an Authorization header and Claude-style endpoints "
                    "an x-api-key header."
                ),
            )
            ai_custom_headers: dict[str, str | None] | None = cfg(
                (
                    "Extra HTTP headers for the custom endpoint. Write ${VAR} to insert an environment variable, "
                    "so secrets stay out of config files. A null value removes a header MultiQC would send. "
                    "When set, the API key environment variable is optional."
                ),
                examples=[{"x-api-key": "${MY_GATEWAY_TOKEN}", "Authorization": None}],
            )
            ai_custom_response_path: str | None = cfg(
                (
                    "Dotted path to the answer text in the custom endpoint's JSON response, "
                    "for endpoints that don't use the standard OpenAI or Claude response format."
                ),
                examples=["completion.content", "choices.0.message.content"],
            )
            ai_custom_client: str | None = cfg(
                (
                    "Python class that sends prompts to your own AI service, given as 'package.module:ClassName'. "
                    "Used with ai_provider: custom instead of ai_custom_endpoint. "
                    "The class must subclass multiqc.core.ai.Client."
                ),
                pattern=r"^[\w.]+:\w+$",
                examples=["my_lab.llm:GatewayClient"],
            )
            seqera_website: str | None = cfg(
                "Seqera Platform URL for 'Chat with Seqera AI' links in the report. "
                "When not set, it is worked out from seqera_api_url.",
            )
            seqera_api_url: str | None = cfg(
                "Base URL for the Seqera Platform API. Defaults to the public instance.",
            )
        with group("Tuning"):
            ai_retries: int | None = cfg(
                "Number of times to retry an AI request on transient errors.",
                gt=0,
            )
            ai_extra_query_options: dict[str, Any] | None = cfg(
                (
                    "Extra request-body fields merged into the AI request payload (provider-specific). "
                    "A null value removes a field MultiQC would otherwise send."
                ),
                examples=[{"seed": 42}, {"model": None}],
            )
            ai_custom_context_window: int | None = cfg(
                (
                    "Override the model's context window in tokens. By default MultiQC asks the provider, "
                    "then uses what it knows about the model family, then assumes 128,000 tokens."
                ),
                gt=0,
            )
            ai_max_completion_tokens: int | None = cfg(
                (
                    "Maximum output tokens for the AI response, including reasoning or thinking tokens. "
                    "Defaults to 16,000 for Claude; other providers use the model's own maximum."
                ),
                gt=0,
            )
            ai_reasoning_effort: str | None = cfg(
                (
                    "Reasoning effort, passed to the provider as given (OpenAI reasoning_effort, "
                    "Claude output_config.effort). The levels depend on the model, eg. low, medium, high, xhigh, max. "
                    "If the model rejects it, the request is sent without it."
                ),
                examples=["low", "high"],
            )
            ai_extended_thinking: bool | None = cfg(
                (
                    "Turn on extended thinking for Claude models: adaptive thinking on Claude 4.6 and later, "
                    "a token budget on older models. When off, each model uses its own default."
                ),
            )
            ai_thinking_budget_tokens: int | None = cfg(
                "Token budget for extended thinking on Claude models older than 4.6.",
                gt=0,
            )

    with section("MegaQC"), group("MegaQC Integration"):
        megaqc_url: str | None = cfg(
            "URL of a MegaQC instance to upload report data to after generation.",
        )
        megaqc_access_token: str | None = cfg(
            "Auth token for the MegaQC instance.",
        )
        megaqc_timeout: int | None = cfg(
            "Upload timeout in seconds when posting to MegaQC.",
            gt=0,
        )
        megaqc_upload: bool | None = cfg(
            "Upload report data to MegaQC after generation. Requires megaqc_url and megaqc_access_token.",
        )

    with section("Performance & Debugging"):
        with group("Profiling"):
            profile_runtime: bool | None = cfg(
                "Time each module and include the breakdown in the report.",
            )
            profile_memory: bool | None = cfg(
                "Track peak memory per module. Adds runtime overhead.",
            )
        with group("Logging"):
            verbose: bool | None = cfg("Print extra debug log messages to the terminal.")
            no_ansi: bool | None = cfg("Disable ANSI colour codes in terminal output.")
            quiet: bool | None = cfg("Suppress non-essential log messages.")
        with group("Linting"):
            strict: bool | None = cfg("Treat module warnings as errors. Stricter than lint.")
            lint: bool | None = cfg(
                "Deprecated. Run module linting and fail the build on issues. Used in MultiQC's own tests, rarely useful otherwise.",
                deprecated="Use `--lint` command-line flag instead.",
            )
        with group("Developer"):
            development: bool | None = cfg(
                "Enable developer-mode features such as live JS reloading. For internal use.",
            )
            report_readerrors: bool | None = cfg(
                "Surface file read errors in the log instead of silently skipping them.",
            )
            preserve_module_raw_data: bool | None = cfg(
                "Keep each module's raw parsed data in memory after report generation. Used by Python API consumers.",
            )
        with group("Version check"):
            no_version_check: bool | None = cfg(
                "Skip the network check for newer MultiQC versions on startup.",
            )
            version_check_url: str | None = cfg(
                "URL queried by MultiQC's own update check. Set to override the default endpoint.",
            )

    model_config = ConfigDict(extra="allow")  # Allow additional fields that aren't in the schema


@lru_cache(maxsize=1)
def config_to_schema() -> dict[str, Any]:
    """Convert the config schema to a JSON Schema dict.

    Cached: Pydantic rebuilds the schema (~10ms) on every
    ``model_json_schema()`` call, and ``multiqc/config.py:load_config_file``
    fires this once per loaded config file. The schema is static for a process
    lifetime, so a one-shot cache is safe.
    """
    return MultiQCConfig.model_json_schema()
