from pathlib import Path

import pytest

from multiqc import config, report, reset
from multiqc.base_module import ModuleNoSamplesFound
from multiqc.modules.spades.spades import MultiqcModule


@pytest.fixture(autouse=True)
def _reset_multiqc_state():
    reset()
    config.strict = True
    config.preserve_module_raw_data = True
    yield
    reset()


def _make_spades_log(
    sample_dir: Path,
    version: str = "4.3.0",
    finished: bool = True,
    with_warning: bool = False,
) -> Path:
    sample_dir.mkdir(parents=True, exist_ok=True)
    warn_line = (
        "  0:00:39.834    11M / 1313M WARN    General                 "
        "(kmer_coverage_model.cpp   : 367)   Failed to determine erroneous kmer threshold. Threshold set to: 0"
    )
    kmer_blocks = [
        ("K21", "12.8943", "6726934", "21619"),
        ("K33", "11.4116", "6785598", "8402"),
        ("K55", "8.94068", "6751806", "6356"),
        ("K77", "6.59278", "6708330", "5782"),
    ]

    lines = [
        f"  SPAdes version: {version}",
        "======= SPAdes pipeline started.",
    ]

    for k_label, cov, length, edges in kmer_blocks:
        lines.extend(
            [
                f"===== {k_label} started.",
                "  0:00:10.000    10M / 100M INFO    General                 (simplification.cpp        : 508)   After simplification:",
                f"  0:00:10.001    10M / 100M INFO    General                 (simplification.cpp        : 509)     Average coverage = {cov}",
                f"  0:00:10.002    10M / 100M INFO    General                 (simplification.cpp        : 510)     Total length = {length}",
                f"  0:00:10.003    10M / 100M INFO    General                 (simplification.cpp        : 512)     Edges: {edges}",
                f"===== {k_label} finished.",
            ]
        )
        if k_label == "K77" and with_warning:
            lines.append(warn_line)

    if finished:
        status_line = (
            "======= SPAdes pipeline finished WITH WARNINGS!"
            if with_warning
            else "======= SPAdes pipeline finished."
        )
        lines.append(status_line)
        if with_warning:
            lines.extend(
                [
                    "=== Error correction and assembling warnings:",
                    f" * {warn_line.strip()}",
                    f"======= Warnings saved to {sample_dir / 'warnings.log'}",
                ]
            )
        lines.append(f"SPAdes log can be found here: {sample_dir / 'spades.log'}")

    log_path = sample_dir / "spades.log"
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return log_path


def _bar_sample_counts(plot_id: str, sample_name: str) -> dict[str, float]:
    plot = report.plot_by_id[plot_id]
    counts: dict[str, float] = {}
    for dataset in plot.datasets:
        samples = getattr(dataset, "samples", [])
        if sample_name not in samples:
            continue
        idx = samples.index(sample_name)
        for cat in getattr(dataset, "cats", []):
            cat_name = getattr(cat, "name", "")
            cat_data = getattr(cat, "data", [])
            if idx < len(cat_data) and cat_data[idx] is not None:
                counts[cat_name] = float(cat_data[idx])
    return counts


def test_multi_sample_parsing_and_warning_dedup(tmp_path: Path):
    s_warn = tmp_path / "3736328"
    s_clean_a = tmp_path / "3734423A"
    s_clean_b = tmp_path / "3734423B"

    _make_spades_log(s_warn, version="4.3.0", finished=True, with_warning=True)
    _make_spades_log(s_clean_a, version="4.3.0", finished=True, with_warning=False)
    _make_spades_log(s_clean_b, version="4.3.0", finished=True, with_warning=False)

    report.analysis_files = [str(tmp_path)]
    report.search_files(["spades"])

    MultiqcModule()
    raw = report.saved_raw_data["multiqc_spades"]

    assert set(raw.keys()) == {"3736328", "3734423A", "3734423B"}

    # Warning appears once inline and once in the summary block -> should count as 1, not 2
    assert raw["3736328"]["warnings"] == 1
    assert (
        _bar_sample_counts("spades_warnings_plot", "3736328").get("Erroneous k-mers")
        == 1.0
    )
    assert raw["3736328"]["finished"] is True
    assert raw["3736328"]["final_k"] == 77
    assert raw["3736328"]["final_length"] == 6708330.0
    assert raw["3736328"]["final_edges"] == 5782.0
    assert raw["3736328"]["final_coverage"] == pytest.approx(6.59278)

    # Clean runs without warnings.log still parse cleanly
    assert raw["3734423A"]["warnings"] == 0
    assert raw["3734423B"]["warnings"] == 0

    for plot_id in [
        "spades_summary_table",
        "spades_line_edges",
        "spades_line_total_length",
        "spades_line_avg_coverage",
        "spades_warnings_plot",
    ]:
        assert plot_id in report.plot_by_id


def test_unfinished_log_and_standalone_warnings_log(tmp_path: Path):
    unfinished_dir = tmp_path / "2198349"
    unfinished_dir.mkdir(parents=True)
    (unfinished_dir / "spades.log").write_text(
        "  SPAdes version: 4.3.0\n"
        "======= SPAdes pipeline started.\n"
        "===== K21 started.\n"
        "  0:00:05.000    10M / 100M INFO    General                 (simplification.cpp        : 508)   After simplification:\n"
        "  0:00:05.001    10M / 100M INFO    General                 (simplification.cpp        : 510)     Total length = 123456\n",
        encoding="utf-8",
    )

    warn_only_dir = tmp_path / "2201556"
    warn_only_dir.mkdir(parents=True)
    (warn_only_dir / "warnings.log").write_text(
        "0:00:12.000    10M / 100M WARN    General                 (insert_size.cpp           : 100)   Estimated insert size is very small\n",
        encoding="utf-8",
    )

    report.analysis_files = [str(tmp_path)]
    report.search_files(["spades"])

    MultiqcModule()
    raw = report.saved_raw_data["multiqc_spades"]

    assert raw["2198349"]["finished"] is False
    assert raw["2198349"]["final_k"] == 21
    assert raw["2198349"]["final_length"] == 123456.0

    assert raw["2201556"]["finished"] is False
    assert raw["2201556"]["warnings"] == 1
    assert (
        _bar_sample_counts("spades_warnings_plot", "2201556").get("Small insert size")
        == 1.0
    )


def test_no_samples_found(tmp_path: Path):
    empty_dir = tmp_path / "empty_run"
    empty_dir.mkdir(parents=True)
    (empty_dir / "unrelated.txt").write_text("nothing here\n", encoding="utf-8")

    report.analysis_files = [str(tmp_path)]
    report.search_files(["spades"])

    with pytest.raises(ModuleNoSamplesFound):
        MultiqcModule()
