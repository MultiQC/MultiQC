import json
import logging
from typing import Any

import pytest

from multiqc import config, report, reset
from multiqc.modules.fastp import MultiqcModule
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
        ([10, 20, 0], 70, {0: 10.0, 1: 20.0}),
        ([10, 20, 0], 0, {0: 100.0 / 3.0, 1: 200.0 / 3.0}),
        ([10, 30, 0], 0, {0: 25.0, 1: 75.0}),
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


def test_insert_size_plot_peaks_where_fastp_reports_it():
    path = testing.data_dir() / "modules/fastp/repo_example/fastp.json"
    report.analysis_files = [path]
    report.search_files(["fastp"])
    (insert_sizes,) = MultiqcModule().fastp_insert_size_data.values()

    assert max(insert_sizes, key=insert_sizes.__getitem__) == json.loads(path.read_text())["insert_size"]["peak"] == 95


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
