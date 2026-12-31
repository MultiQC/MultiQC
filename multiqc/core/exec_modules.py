# Deferred until first use on Python 3.15+ (PEP 810 lazy imports); ignored on older versions
__lazy_modules__ = ["rich.panel", "rich.syntax"]

import logging
import sys
import time
import traceback
import tracemalloc
from collections.abc import Callable
from importlib.metadata import EntryPoint

import rich
from rich.panel import Panel
from rich.syntax import Syntax

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.core import plugin_hooks, software_versions
from multiqc.core.exceptions import NoAnalysisFound, RunError
from multiqc.core.special_case_modules.load_multiqc_data import LoadMultiqcData
from multiqc.types import Anchor

logger = logging.getLogger(__name__)


def trace_memory(stage: str):
    if config.profile_memory:
        mem_current, mem_peak = tracemalloc.get_traced_memory()
        logger.warning(f"Memory {stage}: {mem_current:,d}b, peak: {mem_peak:,d}b")


def exec_modules(mod_dicts_in_order: list[dict[str, dict]]) -> None:
    """
    Execute the modules that have been found and loaded.
    """
    # First, load existing state from multiqc_data.json. Can't run this as a regular module because it needs
    # to modify the multiqc.report singleton
    # In interactive sessions report.modules may already hold modules from earlier calls
    modules_before_load = {id(m) for m in report.modules}
    LoadMultiqcData()
    loaded_modules = [m for m in report.modules if id(m) not in modules_before_load]

    # Modules loaded from parquet are added to report.modules before any module runs, so remember where
    # top_modules / module_order put each module and sort the report by that once the modules have run.
    # Match by anchor first, so repeated modules keep their own slots.
    order_idx_by_mod_dict = {id(m): idx for idx, m in enumerate(mod_dicts_in_order)}
    order_idx_by_key: dict[str, int] = {}
    for idx, m in enumerate(mod_dicts_in_order):
        mod_id, mod_cfg = next(iter(m.items()))
        if mod_cfg and mod_cfg.get("anchor"):
            order_idx_by_key.setdefault(mod_cfg["anchor"], idx)
        order_idx_by_key.setdefault(mod_id, idx)
    order_idx_by_module: dict[int, int] = {}
    custom_children: set[int] = set()
    for loaded in loaded_modules:
        key = loaded.anchor if loaded.anchor in order_idx_by_key else loaded.id
        if key in order_idx_by_key:
            order_idx_by_module[id(loaded)] = order_idx_by_key[key]

    # Only run the modules for which any files were found
    non_empty_modules = {key.split("/")[0].lower() for key, files in report.files.items() if len(files) > 0}
    mod_dicts_in_order = [
        m
        for m in mod_dicts_in_order
        if next(iter(m.keys())).lower() in non_empty_modules
        # Always run custom content, as it can have data purely from a MultiQC config file (no search files)
        or next(iter(m.keys())).lower() == "custom_content"
    ]

    # Handle repeated modules: check anchors for possible duplicates. Modules with same anchor
    # will be merged into one module, so need to make sure they are different for repeated modules.
    for mod_dict in mod_dicts_in_order:
        mod_id, mod_cust_config = next(iter(mod_dict.items()))
        anchor = mod_cust_config.get("anchor") or mod_id
        anchor = Anchor(report.save_htmlid(str(anchor)))
        if anchor != mod_id:
            mod_cust_config["anchor"] = anchor

    # Special-case software_versions module must be run in the end
    mod_dicts_in_order = [m for m in mod_dicts_in_order if next(iter(m.keys())).lower() != "software_versions"]
    mod_names = [next(iter(m.keys())) for m in mod_dicts_in_order]
    if not required_logs_found(mod_names):
        raise RunError()

    # Run the modules!
    plugin_hooks.mqc_trigger("before_modules")
    sys_exit_code = 0
    total_mods_starttime = time.time()

    for mod_idx, mod_dict in enumerate(mod_dicts_in_order):
        mod_starttime = time.time()
        if config.profile_memory:
            tracemalloc.start()

        this_module: str = next(iter(mod_dict.keys()))
        logger.debug(f"Running module: {this_module}")
        mod_cust_config = next(iter(mod_dict.values())) or {}
        # noinspection PyBroadException
        try:
            entry_point: EntryPoint = config.avail_modules[this_module]
            module_initializer: Callable[[], BaseMultiqcModule | list[BaseMultiqcModule]] = entry_point.load()
            # Attributes stashed on the loaded entry point for the module to pick up.
            module_initializer.mod_cust_config = mod_cust_config  # type: ignore[attr-defined]
            module_initializer.mod_id = this_module  # type: ignore[attr-defined]

            # *********************************************
            # RUN MODULE. Heavy part. Run module logic to parse logs and prepare plot data.
            try:
                these_modules: BaseMultiqcModule | list[BaseMultiqcModule] = module_initializer()
            finally:
                # Otherwise they stick to the class and leak into later runs in the same session
                del module_initializer.mod_cust_config, module_initializer.mod_id  # type: ignore[attr-defined]
            # END RUN MODULE
            # *********************************************

            # Single module initializer can create multiple module objects (see custom_content)
            if not isinstance(these_modules, list):
                these_modules = [these_modules]

            # Clean up non-base attribute to save memory.
            trace_memory("before cleaning up attributes")
            for module in these_modules:
                module.clean_child_attributes()
            trace_memory("after cleaning up attributes")

            # Override duplicated outputs
            new_anchors = {m.anchor for m in these_modules}
            for prev_mod in report.modules:
                for new_mod in these_modules:
                    if prev_mod.anchor == new_mod.anchor:
                        new_mod.merge(prev_mod)
                        logger.info(f'Updating module "{prev_mod.name}"')
            report.modules = [m for m in report.modules if m.anchor not in new_anchors]
            report.modules.extend(these_modules)
            for module in these_modules:
                position = order_idx_by_mod_dict[id(mod_dict)]
                if this_module == "custom_content" and module.id in order_idx_by_key:
                    # Keep custom sections next to their parent, after the core module.
                    position = order_idx_by_key[module.id]
                    custom_children.add(id(module))
                order_idx_by_module[id(module)] = position

        except ModuleNoSamplesFound:
            logger.debug(f"No samples found: {this_module}")

        except UserWarning:  # UserWarning deprecated from 1.16
            msg = f"DEPRECIATED: Please raise 'ModuleNoSamplesFound' instead of 'UserWarning' in module: {this_module}"
            if config.strict:
                logger.error(msg)
                report.lint_errors.append(msg)
            else:
                logger.debug(msg)
            logger.debug(f"No samples found: {this_module}")

        except KeyboardInterrupt:
            raise

        except:  # noqa: E722
            if config.strict:
                # Crash quickly in the strict mode. This can be helpful for interactive debugging of modules.
                raise

            # Flag the error, but carry on.
            # A local, not a class attribute: class scope is not visible to the methods.
            # B023 is safe as the class is rendered within this loop iteration.
            exc_name = type(sys.exc_info()[1]).__name__

            class CustomTraceback:
                def __rich_console__(self, console: rich.console.Console, options: rich.console.ConsoleOptions):
                    issue_url = (
                        f"https://github.com/MultiQC/MultiQC/issues/new?template=bug_report.md&title="
                        f"{this_module}%20module%20-%20{exc_name}"  # noqa: B023
                    )
                    err_msg = (
                        f"Please copy this log and report it at [bright_blue][link={issue_url}]"
                        f"https://github.com/MultiQC/MultiQC/issues[/link][/] \n"
                        f"[bold underline]Please attach a file that triggers the error.[/] "
                    )
                    if report.last_found_file:
                        err_msg += f"The last file found was: [green]{report.last_found_file}[/]\n"

                    yield err_msg
                    yield Syntax(traceback.format_exc(), "python")

                def __rich_measure__(self, console: rich.console.Console, options: rich.console.ConsoleOptions):
                    tb_width = max([len(line) for line in traceback.format_exc().split("\n")])
                    log_width = 71
                    if report.last_found_file:
                        log_width += len(report.last_found_file)
                    panel_width = max(tb_width, log_width)
                    return rich.console.Measurement(panel_width, panel_width)

            from multiqc.core.log_and_rich import rich_console_print

            rich_console_print(
                Panel(
                    CustomTraceback(),
                    title=f"Oops! The '[underline]{this_module}[/]' MultiQC module broke...",
                    expand=False,
                    border_style="red",
                    style="on #272822",
                )
            )
            # Still log.debug this so that it ends up in the log file - above is just stderr for now
            logger.debug(
                f"Oops! The '{this_module}' MultiQC module broke...\n"
                + ("=" * 80)
                + "\n"
                + traceback.format_exc()
                + ("=" * 80)
            )
            # Exit code 1 for CI failures etc
            sys_exit_code = 1

        report.runtimes.mods[mod_names[mod_idx]] = time.time() - mod_starttime
        if config.profile_memory:
            mem_current, mem_peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            report.peak_memory_bytes_per_module[mod_names[mod_idx]] = mem_peak
            report.diff_memory_bytes_per_module[mod_names[mod_idx]] = mem_current
            logger.warning(
                f"{this_module}: memory change: {mem_current:,d}b, peak during module execution: {mem_peak:,d}b"
            )
        if config.profile_runtime:
            logger.warning(f"{this_module}: module run time: {report.runtimes.mods[mod_names[mod_idx]]:.2f}s")

    report.runtimes.total_mods = time.time() - total_mods_starttime

    if loaded_modules or custom_children:
        # Stable sort. Modules with no position in the requested order stay first, as before: custom content
        # from parquet, and parquet modules left out of this run by --module / --exclude.
        report.modules.sort(key=lambda m: (order_idx_by_module.get(id(m), -1), id(m) in custom_children))

    # Again, if config.require_logs is set, check if for all explicitly requested
    # modules samples were found.
    if not required_logs_found([m.id for m in report.modules]):
        raise RunError()

    # Update report with software versions provided in configs
    software_versions.update_versions_from_config()

    # Did we find anything?
    if len(report.modules) == 0:
        raise NoAnalysisFound("No analysis results found", sys_exit_code=sys_exit_code)

    plugin_hooks.mqc_trigger("after_modules")


def required_logs_found(modules_with_logs):
    if config.require_logs:
        required_modules_with_no_logs = [
            m
            for m in getattr(config, "run_modules", [])
            if m.lower() not in [m.lower() for m in modules_with_logs]
            and m.lower() not in getattr(config, "exclude_modules", [])
        ]
        if required_modules_with_no_logs:
            logger.critical(
                "The following modules were explicitly requested but no log files were found: {}".format(
                    ", ".join(required_modules_with_no_logs)
                )
            )
            return False
    return True
