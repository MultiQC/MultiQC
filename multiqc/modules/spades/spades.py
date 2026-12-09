import logging
import os
import re
from collections import defaultdict
from copy import deepcopy
from typing import Any

from multiqc import config
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, linegraph, table
from multiqc.plots.bargraph import BarPlotConfig
from multiqc.plots.linegraph import LinePlotConfig
from multiqc.plots.table_object import TableConfig

log = logging.getLogger(__name__)


class MultiqcModule(BaseMultiqcModule):
    """
    Parses SPAdes assembly logs (`spades.log` and `warnings.log`) to summarize
    pipeline completion, warning counts, and per-k-mer simplification metrics.

    Because SPAdes commonly writes `spades.log` inside a sample-named directory,
    the module resolves sample names from the parent directory when the filename
    is `spades.log` or `warnings.log`.

    #### Configuration

    ```yaml
    spades:
      warn_threshold: 1
    ```

    Tested against SPAdes 4.3.0 logs.
    """

    def __init__(self):
        super().__init__(
            name="SPAdes",
            anchor="spades",
            href="https://ablab.github.io/spades/",
            info="De novo genome assembly toolkit for short, long, and hybrid reads.",
            doi="10.1002/cpbi.102",
            license="GPL-2.0",
            license_url="https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html",
        )

        spades_cfg = getattr(config, "spades", {})
        warn_threshold = spades_cfg.get("warn_threshold", 1)

        data_by_sample: dict[str, dict[str, Any]] = {}
        kmer_stats_by_sample: dict[str, dict[int, dict[str, float]]] = {}
        warning_types_by_sample: dict[str, dict[str, int]] = defaultdict(
            lambda: defaultdict(int)
        )
        samples_with_main_log: set[str] = set()

        # Primary source: spades.log
        for f in self.find_log_files("spades/log", filehandles=True):
            s_name = self._resolve_sample_name(f)
            if self.is_ignore_sample(s_name):
                continue

            parsed = self._parse_spades_log(f)
            if not parsed:
                continue

            if s_name in data_by_sample:
                log.debug(f"Duplicate sample name found! Overwriting: {s_name}")

            version = parsed.pop("version", None)
            self.add_software_version(version, sample=s_name)

            kmer_stats = parsed.pop("kmer_stats", {})
            warn_breakdown = parsed.pop("warning_breakdown", {})

            data_by_sample[s_name] = parsed
            kmer_stats_by_sample[s_name] = kmer_stats
            warning_types_by_sample[s_name] = defaultdict(int, warn_breakdown)
            samples_with_main_log.add(s_name)
            self.add_data_source(f, s_name=s_name)

        # Fallback source: standalone warnings.log when no spades.log was matched for the sample
        for f in self.find_log_files("spades/warnings", filehandles=True):
            s_name = self._resolve_sample_name(f)
            if self.is_ignore_sample(s_name) or s_name in samples_with_main_log:
                continue

            warn_count, warn_breakdown = self._parse_warnings_log(f)
            if s_name not in data_by_sample:
                data_by_sample[s_name] = {
                    "warnings": warn_count,
                    "finished": False,
                    "final_length": 0.0,
                    "final_edges": 0.0,
                    "final_coverage": 0.0,
                }
                self.add_software_version(None, sample=s_name)
            else:
                data_by_sample[s_name]["warnings"] = warn_count

            warning_types_by_sample[s_name] = defaultdict(int, warn_breakdown)
            self.add_data_source(f, s_name=s_name)

        data_by_sample = self.ignore_samples(data_by_sample)
        if not data_by_sample:
            raise ModuleNoSamplesFound

        log.info(f"Found {len(data_by_sample)} reports")

        self._add_tables_and_general_stats(data_by_sample, warn_threshold)
        self._add_kmer_line_plots(kmer_stats_by_sample)
        self._add_warnings_plot(warning_types_by_sample)

        export_data: dict[str, dict[str, Any]] = {}
        for s_name, d in data_by_sample.items():
            row = dict(d)
            for k_val, k_metrics in sorted(
                kmer_stats_by_sample.get(s_name, {}).items()
            ):
                for m_key, m_val in k_metrics.items():
                    row[f"k{k_val}_{m_key}"] = m_val
            export_data[s_name] = row

        self.write_data_file(export_data, "multiqc_spades")

    def _resolve_sample_name(self, f: dict[str, Any]) -> str:
        fn = f.get("fn", "")
        root = f.get("root", "")
        if fn in {"spades.log", "warnings.log"} and root:
            parent_name = os.path.basename(os.path.normpath(root))
            if parent_name:
                return self.clean_s_name(parent_name, f, root=os.path.dirname(root))
        return f["s_name"]

    def _parse_spades_log(self, f: dict[str, Any]) -> dict[str, Any]:
        version: str | None = None
        finished: bool = False
        in_warning_summary: bool = False
        saw_warning_summary: bool = False
        summary_warnings: list[str] = []
        inline_warnings: list[str] = []

        current_k: int | None = None
        kmer_stats: dict[int, dict[str, float]] = {}

        for line in f["f"]:
            line_s = line.strip()

            if version is None:
                m_ver = re.search(r"SPAdes version:\s*([\d.]+)", line_s)
                if m_ver:
                    version = m_ver.group(1)

            m_k_start = re.search(r"=+\s*K(\d+)\s+started", line_s)
            if m_k_start:
                current_k = int(m_k_start.group(1))
                kmer_stats.setdefault(current_k, {})
                continue

            if current_k is not None:
                m_cov = re.search(r"Average coverage\s*=\s*([\d.eE+-]+)", line_s)
                m_len = re.search(r"Total length\s*=\s*(\d+)", line_s)
                m_edges = re.search(r"\bEdges:\s*(\d+)", line_s)

                if m_cov:
                    kmer_stats[current_k]["avg_coverage"] = float(m_cov.group(1))
                if m_len:
                    kmer_stats[current_k]["total_length"] = float(m_len.group(1))
                if m_edges:
                    kmer_stats[current_k]["edges"] = float(m_edges.group(1))

            if re.search(r"=+\s*K\d+\s+finished", line_s):
                current_k = None
                continue

            if "=== Error correction and assembling warnings:" in line_s:
                in_warning_summary = True
                saw_warning_summary = True
                continue
            if in_warning_summary and (
                "======= Warnings saved to" in line_s
                or "SPAdes log can be found here:" in line_s
            ):
                in_warning_summary = False
                continue

            if "WARN" in line_s and "======= SPAdes pipeline finished" not in line_s:
                msg = re.sub(r"^\*\s*", "", line_s).strip()
                if in_warning_summary:
                    if msg not in summary_warnings:
                        summary_warnings.append(msg)
                elif msg not in inline_warnings:
                    inline_warnings.append(msg)

            if "======= SPAdes pipeline finished" in line_s:
                finished = True

        active_warnings = summary_warnings if saw_warning_summary else inline_warnings
        warning_breakdown: dict[str, int] = defaultdict(int)
        for msg in active_warnings:
            warning_breakdown[self._classify_warning(msg)] += 1

        final_k = max(kmer_stats.keys()) if kmer_stats else None
        final_metrics = kmer_stats[final_k] if final_k is not None else {}

        return {
            "version": version,
            "finished": finished,
            "warnings": len(active_warnings),
            "final_k": final_k if final_k is not None else 0,
            "final_length": final_metrics.get("total_length", 0.0),
            "final_edges": final_metrics.get("edges", 0.0),
            "final_coverage": final_metrics.get("avg_coverage", 0.0),
            "kmer_stats": kmer_stats,
            "warning_breakdown": dict(warning_breakdown),
        }

    def _parse_warnings_log(self, f: dict[str, Any]) -> tuple[int, dict[str, int]]:
        warnings: list[str] = []
        for line in f["f"]:
            line_s = line.strip()
            if "WARN" in line_s:
                msg = re.sub(r"^\*\s*", "", line_s).strip()
                if msg and msg not in warnings:
                    warnings.append(msg)

        breakdown: dict[str, int] = defaultdict(int)
        for msg in warnings:
            breakdown[self._classify_warning(msg)] += 1

        return len(warnings), dict(breakdown)

    def _classify_warning(self, line: str) -> str:
        lower = line.lower()
        if "erroneous kmer" in lower or "erroneous k-mer" in lower:
            return "Erroneous k-mers"
        if "insert size" in lower:
            return "Small insert size"
        return "Other warnings"

    def _add_tables_and_general_stats(
        self, data_by_sample: dict[str, dict[str, Any]], warn_threshold: int
    ) -> None:
        summary_data: dict[str, dict[str, Any]] = {}
        statuses: dict[str, list[str]] = {"pass": [], "warn": [], "fail": []}

        for s_name, d in data_by_sample.items():
            w_count = int(d.get("warnings", 0))
            is_finished = bool(d.get("finished", False))

            summary_data[s_name] = {
                "warnings": w_count,
                "final_length": d.get("final_length", 0.0),
                "final_edges": d.get("final_edges", 0.0),
                "final_coverage": d.get("final_coverage", 0.0),
                "completed": 1 if is_finished else 0,
            }

            if not is_finished:
                statuses["fail"].append(s_name)
            elif w_count >= warn_threshold:
                statuses["warn"].append(s_name)
            else:
                statuses["pass"].append(s_name)

        headers: dict[str, dict[str, Any]] = {
            "warnings": {
                "title": "Warnings",
                "description": "Number of warning messages recorded by SPAdes",
                "scale": "OrRd",
                "format": "{:,.0f}",
                "hidden": False,
            },
            "final_length": {
                "title": "Final Length",
                "description": "Total assembled graph length after simplification at final k-mer (bp)",
                "scale": "Blues",
                "shared_key": "base_count",
                "format": "{:,.0f}",
                "hidden": False,
            },
            "final_edges": {
                "title": "Final Edges",
                "description": "Number of edges after simplification at final k-mer",
                "scale": "Purples",
                "format": "{:,.0f}",
                "hidden": True,
            },
            "final_coverage": {
                "title": "Final Cov",
                "description": "Average coverage after simplification at final k-mer",
                "scale": "YlGnBu",
                "format": "{:,.2f}x",
                "hidden": True,
            },
            "completed": {
                "title": "Finished",
                "description": "Whether the SPAdes pipeline reached completion (1 = yes, 0 = no)",
                "scale": "YlGn",
                "format": "{:,.0f}",
                "hidden": True,
            },
        }

        self.add_section(
            name="SPAdes Summary",
            anchor="spades-summary",
            description="Summary of SPAdes warnings, final k-mer graph size, and pipeline completion.",
            statuses=statuses,
            plot=table.plot(
                summary_data,
                headers,
                pconfig=TableConfig(
                    id="spades_summary_table",
                    title="SPAdes Summary",
                ),
            ),
        )

        self.general_stats_addcols(summary_data, deepcopy(headers))

    def _add_kmer_line_plots(
        self, kmer_stats_by_sample: dict[str, dict[int, dict[str, float]]]
    ) -> None:
        line_specs = [
            (
                "edges",
                "Graph Edges by K-mer",
                "spades-edges-by-kmer",
                "Number of edges after simplification across k-mer sizes.",
                "SPAdes: Graph edges by k-mer",
                "Edges",
            ),
            (
                "total_length",
                "Graph Length by K-mer",
                "spades-length-by-kmer",
                "Total assembled graph length after simplification across k-mer sizes.",
                "SPAdes: Graph length by k-mer",
                "Total length (bp)",
            ),
            (
                "avg_coverage",
                "Coverage by K-mer",
                "spades-coverage-by-kmer",
                "Average coverage after simplification across k-mer sizes.",
                "SPAdes: Average coverage by k-mer",
                "Average coverage",
            ),
        ]

        for metric_key, sec_name, anchor, desc, title, y_label in line_specs:
            line_data: dict[str, dict[str, float]] = {}
            for s_name, k_map in kmer_stats_by_sample.items():
                series = {
                    f"K{k_val}": k_map[k_val][metric_key]
                    for k_val in sorted(k_map.keys())
                    if metric_key in k_map[k_val]
                }
                if series:
                    line_data[s_name] = series

            if not line_data:
                continue

            self.add_section(
                name=sec_name,
                anchor=anchor,
                description=desc,
                plot=linegraph.plot(
                    line_data,
                    pconfig=LinePlotConfig(
                        id=f"spades_line_{metric_key}",
                        title=title,
                        xlab="K-mer size",
                        ylab=y_label,
                    ),
                ),
            )

    def _add_warnings_plot(
        self, warning_types_by_sample: dict[str, dict[str, int]]
    ) -> None:
        categories = ["Erroneous k-mers", "Small insert size", "Other warnings"]
        bar_data: dict[str, dict[str, int]] = {}

        for s_name, breakdown in warning_types_by_sample.items():
            bar_data[s_name] = {cat: int(breakdown.get(cat, 0)) for cat in categories}

        cats = {
            "Erroneous k-mers": {"name": "Erroneous k-mers", "color": "#d95f02"},
            "Small insert size": {"name": "Small insert size", "color": "#7570b3"},
            "Other warnings": {"name": "Other warnings", "color": "#e7298a"},
        }

        self.add_section(
            name="Warnings Breakdown",
            anchor="spades-warnings",
            description="SPAdes warning counts by category per sample.",
            plot=bargraph.plot(
                bar_data,
                cats,
                pconfig=BarPlotConfig(
                    id="spades_warnings_plot",
                    title="SPAdes: Warnings by category",
                    ylab="Warning count",
                ),
            ),
        )
