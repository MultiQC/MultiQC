import json

import pytest

from multiqc import config, report, reset
from multiqc.modules.adapterremoval import MultiqcModule
from multiqc.modules.adapterremoval.v3 import clean_version

V2_SETTINGS = """\
AdapterRemoval ver. 2.2.0
Trimming of single-end reads


[Trimming statistics]
Total number of reads: 10
Number of unaligned reads: 6
Number of well aligned reads: 4
Number of discarded mate 1 reads: 1
Number of singleton mate 1 reads: 9
Number of reads with adapters[1]: 4
Number of retained reads: 9


[Length distribution]
Length\tMate1\tDiscarded\tAll
0\t0\t1\t1
1\t9\t0\t9
"""


@pytest.fixture(autouse=True)
def reset_multiqc_state():
    reset()
    yield
    reset()


def io_section(lengths: list[int], mates: int = 1) -> dict:
    """Block for one type of reads. Both mates of a merged pair are counted in `input_reads`."""
    return {"input_reads": sum(lengths) * mates, "output_reads": sum(lengths), "lengths": lengths}


def output_block(**sections: dict) -> dict:
    """Read types that do not apply to a run are always present, but null."""
    return {key: sections.get(key) for key in ("read1", "read2", "merged", "singleton", "discarded")}


def v3_report(
    input_reads: int,
    output: dict | None,
    processing: list[dict] | None = None,
    demultiplexing: dict | None = None,
    insert_sizes: list[int] | None = None,
) -> dict:
    return {
        "$schema": "https://MikkelSchubert.github.io/adapterremoval/schemas/3.0.x.json",
        "meta": {"version": "3.0.2+9765e930"},
        "summary": {"input": {"reads": input_reads}},
        "demultiplexing": demultiplexing,
        "processing": processing,
        "analyses": {"insert_sizes": insert_sizes},
        "output": output,
    }


def adapters(reads: int) -> dict:
    return {"step": "adapters", "action": "trim", "reads": reads, "bases": reads}


def merging(reads: int) -> dict:
    return {"step": "merging", "action": "merge", "reads": reads, "bases": reads}


def discarded_by(step: str, reads: int) -> dict:
    return {"step": step, "action": "filter", "reads": reads, "bases": reads}


PAIRED_MERGED = v3_report(
    input_reads=20,
    processing=[adapters(5), merging(8), discarded_by("min_length", 2), discarded_by("low_complexity", 1)],
    insert_sizes=[0, 0, 1, 3],
    output=output_block(
        read1=io_section([0, 4]),
        read2=io_section([0, 3, 1]),
        merged=io_section([0, 0, 1, 3], mates=2),
        singleton=io_section([0, 1]),
        discarded=io_section([3]),
    ),
)

SINGLE_END = v3_report(
    input_reads=10,
    processing=[adapters(4), discarded_by("min_length", 0)],
    output=output_block(read1=io_section([0, 2, 8]), discarded=io_section([])),
)

DEMULTIPLEXED = v3_report(
    input_reads=20,
    processing=[adapters(8), discarded_by("min_length", 4)],
    demultiplexing={
        "assigned_reads": 16,
        "ambiguous_reads": 1,
        "unassigned_reads": 3,
        "samples": {
            "sample_a": {"output": output_block(read1=io_section([0, 6]), discarded=io_section([4]))},
            "sample_b": {"output": output_block(read1=io_section([0, 0, 6]), discarded=io_section([]))},
        },
    },
    # Totals for all samples
    output=output_block(read1=io_section([0, 6, 6]), discarded=io_section([4])),
)

REPORT_ONLY = v3_report(input_reads=6, output=None, insert_sizes=[0, 0, 3])


@pytest.fixture
def run_module(tmp_path):
    def _run_module(**reports: dict | str) -> MultiqcModule:
        for name, content in reports.items():
            if isinstance(content, dict):
                (tmp_path / f"{name}.json").write_text(json.dumps(content, indent=2))
            else:
                (tmp_path / f"{name}.settings").write_text(content)
        report.analysis_files = [tmp_path]
        report.search_files(["adapterremoval"])
        return MultiqcModule()

    return _run_module


def section_names(module: MultiqcModule) -> list[str]:
    return [section.name for section in module.sections]


def bar_categories(plot_id: str) -> dict[str, list[float]]:
    return {cat.name: cat.data for cat in report.plot_by_id[plot_id].datasets[0].cats}


def test_v3_paired_end_merged(run_module):
    module = run_module(sample=PAIRED_MERGED)

    assert module.adapter_removal_data == {
        "sample": {
            "input_reads": 20,
            "aligned_total": 5,
            "percent_aligned": 25.0,
            "paired_reads": 8,
            "merged_reads": 8,
            "percent_collapsed": 40.0,
            "singleton_reads": 1,
            "discarded_reads": 3,
            "percent_discarded": 15.0,
        }
    }
    # A merged pair results in a single read
    assert module.len_dist_plot_data["collapsed"]["sample"] == {0: 0, 1: 0, 2: 1, 3: 3}
    assert module.len_dist_plot_data["all"]["sample"] == {0: 3, 1: 8, 2: 2, 3: 3}
    assert section_names(module) == [
        "Retained and Discarded Reads",
        "Reasons for Discarding Reads",
        "Length Distribution",
        "Insert Sizes",
    ]
    assert bar_categories("adapterremoval_filters_plot") == {"Too Short": [2], "Low Complexity": [1]}


def test_v3_single_end(run_module):
    module = run_module(sample=SINGLE_END)

    assert module.adapter_removal_data == {
        "sample": {
            "input_reads": 10,
            "aligned_total": 4,
            "percent_aligned": 40.0,
            "single_end_reads": 10,
            "discarded_reads": 0,
            "percent_discarded": 0.0,
        }
    }
    labels = [label["name"] for label in report.plot_by_id["adapterremoval_length_dist_plot"].pconfig.data_labels]
    assert "Mate2" not in labels
    assert "Collapsed" not in labels
    assert "Insert Sizes" not in section_names(module)


def test_v3_section_is_kept_if_no_reads_were_discarded(run_module):
    module = run_module(sample=SINGLE_END)

    section = next(section for section in module.sections if section.name == "Reasons for Discarding Reads")
    assert section.plot_anchor is None
    assert ["No reads were discarded" in alert.message for alert in section.alerts] == [True]


def test_v3_unknown_filters_are_shown(run_module):
    run_module(
        sample=v3_report(
            input_reads=3,
            processing=[adapters(0), discarded_by("new_filter", 3)],
            output=output_block(read1=io_section([]), discarded=io_section([3])),
        )
    )

    assert bar_categories("adapterremoval_filters_plot") == {"New Filter": [3]}


def test_v3_demultiplexing(run_module):
    module = run_module(run=DEMULTIPLEXED)

    assert module.adapter_removal_data == {
        # Percentage of the reads that were assigned to a sample
        "run": {"input_reads": 20, "aligned_total": 8, "percent_aligned": 50.0},
        "sample_a": {"single_end_reads": 6, "discarded_reads": 4, "percent_discarded": 40.0},
        "sample_b": {"single_end_reads": 6, "discarded_reads": 0, "percent_discarded": 0.0},
    }
    assert set(module.len_dist_plot_data["all"]) == {"sample_a", "sample_b"}
    assert set(report.plot_by_id["adapterremoval_retained_plot"].datasets[0].samples) == {"sample_a", "sample_b"}
    assert bar_categories("adapterremoval_demultiplexing_plot") == {
        "Assigned": [16],
        "Ambiguous": [1],
        "Unassigned": [3],
    }


@pytest.mark.parametrize(
    ("ignored", "expected"),
    [("run", {"sample_a", "sample_b"}), ("sample_a", {"run", "sample_b"})],
)
def test_v3_demultiplexing_ignore_samples(run_module, monkeypatch, ignored, expected):
    monkeypatch.setattr(config, "sample_names_ignore", [ignored])
    module = run_module(run=DEMULTIPLEXED)

    assert set(module.adapter_removal_data) == expected
    assert set(module.len_dist_plot_data["all"]) == expected - {"run"}
    assert ("Demultiplexing" in section_names(module)) == ("run" in expected)


def test_v3_report_only(run_module):
    module = run_module(sample=REPORT_ONLY)

    assert module.adapter_removal_data == {"sample": {"input_reads": 6}}
    assert section_names(module) == ["Insert Sizes"]


def test_v3_no_input_reads(run_module):
    empty = output_block(read1=io_section([]), discarded=io_section([]))
    module = run_module(sample=v3_report(input_reads=0, processing=[adapters(0)], output=empty))

    assert module.adapter_removal_data["sample"]["percent_aligned"] == 0.0
    assert module.adapter_removal_data["sample"]["percent_discarded"] == 0.0


def test_v2_and_v3_together(run_module):
    module = run_module(old=V2_SETTINGS, new=PAIRED_MERGED)

    assert module.adapter_removal_data["old.settings"]["percent_aligned"] == 40.0
    assert module.adapter_removal_data["new"]["percent_aligned"] == 25.0
    assert list(bar_categories("adapterremoval_retained_plot")) == [
        "Uncollapsed Paired Reads",
        "Singleton R1",
        "Discarded R1",
        "Singletons",
        "Collapsed Reads",
        "Discarded Reads",
    ]
    assert [version for _, version in module.versions["Adapter Removal"]] == ["2.2.0", "3.0.2"]


def test_v3_invalid_json(run_module, tmp_path):
    (tmp_path / "broken.json").write_text(json.dumps(SINGLE_END, indent=2)[:-20])

    with pytest.raises(ValueError, match=r"broken\.json"):
        run_module()


@pytest.mark.parametrize(
    ("version", "expected"),
    [
        ("3.0.2", "3.0.2"),
        ("3.0.0-9765e930", "3.0.0"),
        ("3.0.2+9765e930", "3.0.2"),
        ("AdapterRemoval 3.0.0-alpha3", "3.0.0-alpha3"),
        ("unknown", "unknown"),
    ],
)
def test_v3_clean_version(version, expected):
    assert clean_version(version) == expected
