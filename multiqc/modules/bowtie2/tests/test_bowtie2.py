import pytest

from multiqc import parse_logs, report, reset

PE_LOG = """10000 reads; of these:
  10000 (100.00%) were paired; of these:
    9000 (90.00%) aligned concordantly 0 times
    800 (8.00%) aligned concordantly exactly 1 time
    200 (2.00%) aligned concordantly >1 times
10.00% overall alignment rate
"""


@pytest.fixture
def bowtie2_logs(tmp_path):
    reset()
    for name in ["sample_target", "sample_spikein"]:
        (tmp_path / f"{name}.bowtie2.log").write_text(PE_LOG)
    return tmp_path


def test_plot_id_defaults_to_bowtie2(bowtie2_logs):
    parse_logs(bowtie2_logs, run_modules=["bowtie2"], strict=True)

    assert "bowtie2_pe_plot" in report.plot_by_id


def test_plot_ids_follow_anchor_when_module_runs_twice(bowtie2_logs):
    parse_logs(
        bowtie2_logs,
        module_order=[
            {"bowtie2": {"name": "Bowtie2 (target)", "anchor": "bt2_target", "path_filters": ["*_target.*"]}},
            {"bowtie2": {"name": "Bowtie2 (spike-in)", "anchor": "bt2_spikein", "path_filters": ["*_spikein.*"]}},
        ],
        strict=True,
    )

    assert {"bt2_target_pe_plot", "bt2_spikein_pe_plot"} <= set(report.plot_by_id)
