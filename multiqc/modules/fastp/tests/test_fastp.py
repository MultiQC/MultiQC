import json
import logging
from typing import Any

import pytest

from multiqc import config, report, reset
from multiqc.modules.fastp import MultiqcModule
from multiqc.plots.linegraph import LinePlot
from multiqc.types import Anchor, SectionKey
from multiqc.utils import testing


@pytest.fixture(autouse=True)
def reset_multiqc_state():
    reset()
    yield
    reset()


def run_fastp_module(tmp_path, histogram: list[int] | None, unknown: int | None) -> MultiqcModule:
    insert_size: dict[str, Any] = {"peak": 2}
    if histogram is not None:
        insert_size["histogram"] = histogram
    if unknown is not None:
        insert_size["unknown"] = unknown

    report_path = tmp_path / "sample.fastp.json"
    report_path.write_text(
        json.dumps(
            {
                "summary": {
                    "fastp_version": "0.23.4",
                    "before_filtering": {
                        "total_reads": 100,
                        "total_bases": 1000,
                    },
                    "after_filtering": {
                        "total_reads": 100,
                        "total_bases": 1000,
                    },
                },
                "filtering_result": {
                    "passed_filter_reads": 100,
                },
                "duplication": {
                    "rate": 0.0,
                    "histogram": [100],
                },
                "insert_size": insert_size,
                "command": "fastp --in1 sample.fastq.gz",
            }
        )
    )

    report.analysis_files = [report_path]
    report.search_files(["fastp"])
    return MultiqcModule()


@pytest.mark.parametrize(
    ("histogram", "unknown", "expected"),
    [
        ([10, 20, 0], 70, {1: 10.0, 2: 20.0}),
        ([10, 20, 0], 0, {1: 100.0 / 3.0, 2: 200.0 / 3.0}),
        ([10, 30, 0], 0, {1: 25.0, 2: 75.0}),
    ],
)
def test_insert_size_percentages_include_unknown_pairs(
    tmp_path,
    histogram: list[int],
    unknown: int,
    expected: dict[int, float],
):
    module = run_fastp_module(tmp_path, histogram, unknown)

    assert module.fastp_insert_size_data["sample"] == pytest.approx(expected)


@pytest.mark.parametrize("unknown", [70, 0])
def test_insert_size_omitted_without_classified_pairs(tmp_path, unknown: int):
    module = run_fastp_module(tmp_path, [0, 0, 0], unknown)

    assert module.fastp_insert_size_data == {}


@pytest.mark.parametrize(
    ("histogram", "unknown"),
    [
        (None, 70),
        ([10, 20, 0], None),
    ],
)
def test_insert_size_omitted_when_required_count_is_missing(tmp_path, caplog, histogram, unknown):
    with caplog.at_level(logging.DEBUG, logger="multiqc.modules.fastp.fastp"):
        module = run_fastp_module(tmp_path, histogram, unknown)

    assert module.fastp_insert_size_data == {}
    assert "No insert size plot data: sample" in caplog.text


def top_overrepresented_table(paths) -> dict[str, dict[str, Any]]:
    config.data_format = "json"
    report.analysis_files = paths
    report.search_files(["fastp"])
    MultiqcModule()

    report.plot_by_id["fastp_top_overrepresented_sequences_table"].save_data_files()
    return json.loads((report.data_tmp_dir() / "fastp_top_overrepresented_sequences_table.json").read_text())


def test_overrepresented_sequences_match_fastp_html_report():
    table = top_overrepresented_table([testing.data_dir() / "modules/fastp/repo_example/fastp.json"])

    # read2_before_filtering: 4,504 hits sampled 1 in 20 (default -P), 912,301,317 bases
    assert table["TTTTTTTTTT"]["Occurrences"] == 4_504 * 20
    assert table["TTTTTTTTTT"]["% of bases"] == pytest.approx(100 * 4_504 * 20 * 10 / 912_301_317)


def test_overrepresented_sequences_pool_samples_before_filtering(tmp_path):
    seq = "ACGTACGTAC"
    samples = {
        "a": ("-P 5", {"read1_before_filtering": (1000, 4), "read1_after_filtering": (900, 3)}),
        "b": ("--overrepresentation_sampling=10", {"read1_before_filtering": (3000, 2)}),
    }
    paths = []
    for s_name, (sampling_arg, blocks) in samples.items():
        path = tmp_path / f"{s_name}.fastp.json"
        fastp_json = {
            "summary": {"fastp_version": "0.23.4", "before_filtering": {"total_reads": 100}},
            "command": f"fastp {sampling_arg} --in1 {s_name}.fastq.gz",
        }
        for block, (bases, count) in blocks.items():
            fastp_json[block] = {"total_bases": bases, "overrepresented_sequences": {seq: count}}
        path.write_text(json.dumps(fastp_json))
        paths.append(path)

    table = top_overrepresented_table(paths)

    assert table[seq]["Reports"] == 2
    assert table[seq]["Occurrences"] == 4 * 5 + 2 * 10
    assert table[seq]["% of bases"] == pytest.approx(100 * 40 * len(seq) / (1000 + 3000))


@pytest.mark.parametrize("before_only", [False, True])
def test_before_filtering_display(monkeypatch, before_only: bool):
    def populate_plot_data(module, parsed, sample):
        module.fastp_data[sample] = {
            "before_filtering_total_reads": 100,
            "filtering_result_passed_filter_reads": 90,
            "pct_adapter": 11.0,
        }
        for block in module.fastp_qual_plotdata.values():
            block[sample] = {1: 30.0, 2: 31.0}

    options = {"only_before_filtering": True} if before_only else {}
    monkeypatch.setattr(config, "fastp_config", options, raising=False)
    monkeypatch.setattr(MultiqcModule, "find_log_files", lambda *args, **kwargs: [{}])
    monkeypatch.setattr(MultiqcModule, "parse_fastp_log", lambda self, f: ("sample", {}))
    monkeypatch.setattr(MultiqcModule, "process_parsed_data", populate_plot_data)
    module = MultiqcModule()

    headers = report.general_stats_headers[SectionKey("fastp")]
    assert "before_filtering_total_reads" in headers
    assert "pct_duplication" in headers
    sections = {section.name for section in module.sections}
    plot = report.plot_by_id[Anchor("fastp-seq-quality-plot")]
    assert isinstance(plot, LinePlot)
    labels = [dataset.label for dataset in plot.datasets]
    if before_only:
        assert "pct_adapter" not in headers
        assert "filtering_result_passed_filter_reads" not in headers
        assert "pct_surviving_reads" not in headers
        assert "after_filtering_gc_content" not in headers
        assert "Filtered Reads" not in sections
        assert labels == ["Read 1: Before filtering", "Read 2: Before filtering"]
    else:
        assert "pct_adapter" in headers
        assert "filtering_result_passed_filter_reads" in headers
        assert "pct_surviving_reads" in headers
        assert "after_filtering_gc_content" in headers
        assert "Filtered Reads" in sections
        assert "Read 1: After filtering" in labels
        assert "Merged and filtered" in labels
