import gzip
from pathlib import Path

import pytest

from multiqc import config, report
from multiqc.base_module import ModuleNoSamplesFound
from multiqc.modules.rtgtools import MultiqcModule
from multiqc.modules.rtgtools.rtgtools import parse_summary
from multiqc.plots.bargraph import BarPlot
from multiqc.plots.violin import ViolinPlot
from multiqc.types import Anchor, ColumnKey, SampleGroup, SectionKey

HEADER = "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
SUMMARY = HEADER + "-" * 100 + "\n"
UNFILTERED = "None  8  9  3  2  0.7500  0.8000  0.7742\n"
FILTERED = "10.414  8  9  1  2  0.9000  0.8000  0.8471\n"
KEY = SectionKey("rtgtools")


def run_module(path: Path) -> MultiqcModule:
    report.analysis_files = [str(path)]
    report.search_files(["rtgtools"])
    assert config.avail_modules["rtgtools"].load() is MultiqcModule
    return MultiqcModule()


def test_issue_3434(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "strict", True)
    monkeypatch.setattr(config, "preserve_module_raw_data", True)
    sample = "test8.SEQC2.freebayes"
    counts = "  0  0  259  1625  0.0000  0.0000  0.0000\n"
    (tmp_path / f"{sample}.summary.txt").write_text(SUMMARY + "0.000" + counts + "None" + counts)
    with gzip.open(tmp_path / f"{sample}.weighted_roc.tsv.gz", "wt") as roc:
        roc.write("#Version RTG Tools 3.12.1 / Core 1581c65779 (2021-05-20), ROC output 1.2\n")
    module = run_module(tmp_path)
    assert module.versions["RTG Tools"][0][1] == "3.12.1"
    assert module.saved_raw_data is not None
    rows = module.saved_raw_data["multiqc_rtgtools_vcfeval"]
    assert rows[sample] == {
        "Threshold": "None",
        "True-pos-baseline": 0,
        "True-pos-call": 0,
        "False-pos": 259,
        "False-neg": 1625,
        "Precision": 0,
        "Sensitivity": 0,
        "F-measure": 0,
    }
    assert rows[f"{sample} (threshold 0.000)"] == {**rows[sample], "Threshold": "0.000"}


def test_threshold_table_general_stats_and_counts(tmp_path: Path) -> None:
    (tmp_path / "case.summary.txt").write_text(SUMMARY + FILTERED + UNFILTERED)
    run_module(tmp_path)
    headers = report.general_stats_headers[KEY]
    assert set(headers) == {"Precision", "Sensitivity", "F-measure"}
    assert all(h["min"] == 0 and h["max"] == 1 for h in headers.values())
    stats = report.general_stats_data[KEY][SampleGroup("case")][0].data
    assert [stats[k] for k in headers] == [0.75, 0.8, 0.7742]

    table = report.plot_by_id[Anchor("rtgtools_vcfeval_summary")]
    assert isinstance(table, ViolinPlot)
    section = next(iter(table.datasets[0].dt.section_by_id.values()))
    assert set(section.column_by_key) == set(HEADER.split())
    filtered = section.rows_by_sgroup[SampleGroup("case (threshold 10.414)")][0]
    assert filtered.data[ColumnKey("Precision")].raw == 0.9
    assert filtered.data[ColumnKey("False-pos")].raw == 1

    plot = report.plot_by_id[Anchor("rtgtools_vcfeval_counts")]
    assert isinstance(plot, BarPlot)
    calls, baseline = plot.datasets
    assert calls.samples == baseline.samples == ["case"]
    assert {c.name: c.data for c in calls.cats} == {"True positive calls": [9], "False positives": [3]}
    assert {c.name: c.data for c in baseline.cats} == {"True positive baseline": [8], "False negatives": [2]}


def test_sample_directories_and_threshold_only(tmp_path: Path) -> None:
    for name, row in (("alpha", UNFILTERED), ("beta", FILTERED)):
        directory = tmp_path / name
        directory.mkdir()
        (directory / "summary.txt").write_text((HEADER + row).replace("  ", "\t"))
    (tmp_path / "beta" / "vcfeval.log").write_text("RTG Tools 3.13 / Core build\n")
    module = run_module(tmp_path)
    assert module.versions["RTG Tools"][0][1] == "3.13"
    stats = report.general_stats_data[KEY]
    assert set(stats) == {"alpha", "beta"}
    assert stats[SampleGroup("beta")][0].data[ColumnKey("Precision")] == 0.9


def test_duplicate_replaces_whole_summary(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(config, "preserve_module_raw_data", True)
    # File discovery sorts "case" before the generic "summary" filename.
    (tmp_path / "case.summary.txt").write_text(SUMMARY + FILTERED + UNFILTERED)
    (tmp_path / "case").mkdir()
    (tmp_path / "case" / "summary.txt").write_text(SUMMARY + UNFILTERED)
    run_module(tmp_path)
    assert list(report.saved_raw_data["multiqc_rtgtools_vcfeval"]) == ["case"]


def test_empty_and_unrelated_files(tmp_path: Path) -> None:
    (tmp_path / "summary.txt").touch()
    (tmp_path / "other.summary.txt").write_text("TIN(median)\n")
    with pytest.raises(ModuleNoSamplesFound):
        run_module(tmp_path)


def test_malformed_summary(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="Missing vcfeval"):
        parse_summary(SUMMARY)
    (tmp_path / "broken.summary.txt").write_text(SUMMARY + UNFILTERED.replace("0.7500", "bad"))
    with pytest.raises(ValueError, match="broken.summary.txt"):
        run_module(tmp_path)


def test_no_variants(tmp_path: Path) -> None:
    (tmp_path / "empty.summary.txt").write_text(SUMMARY + "None 0 0 0 0 0 0 0\n")
    section = run_module(tmp_path).sections[-1]
    assert section.plot_anchor is None
    assert section.alerts[0].affected_samples == ["empty"]
