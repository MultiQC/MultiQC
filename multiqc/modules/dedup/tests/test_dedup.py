"""Unit tests for the DeDup module with reports from DeDup and from dedup-rs.

dedup-rs (https://github.com/apeltzer/dedup-rs) is a Rust port of DeDup that writes the same
`.dedup.json` report, with "dedup-rs" as its tool name. Both fixtures are real reports of the
same 20-read test BAM: DeDup 0.13.0 and dedup-rs 1.0.0 give identical metrics.
"""

import pytest

from multiqc import report
from multiqc.base_module import ModuleNoSamplesFound
from multiqc.modules.dedup import MultiqcModule

METRICS = """  "metrics": {
    "total_reads": 20,
    "mapped_reads": 20,
    "merged_removed": 3,
    "forward_removed": 1,
    "total_removed": 5,
    "reverse_removed": 1,
    "dup_rate": "0.25",
    "clusterfactor": "1.33"
  }
}"""


def report_json(tool_name: str, version: str, sample_name: str) -> str:
    return f"""{{
  "metadata": {{
    "tool_name": "{tool_name}",
    "version": "{version}",
    "sample_name": "{sample_name}"
  }},
{METRICS}"""


DEDUP_JSON = report_json("DeDup", "0.13.0", "sample_java.bam")
DEDUP_RS_JSON = report_json("dedup-rs", "1.0.0", "sample_rust.bam")


@pytest.fixture
def run_dedup_module(tmp_path):
    """Factory: write each `filename: content` pair to a temp dir and run the DeDup module on it."""

    def _run(files: dict[str, str]):
        for filename, content in files.items():
            (tmp_path / filename).write_text(content)
        report.reset()
        report.analysis_files = [tmp_path]
        report.search_files(["dedup"])
        return MultiqcModule()

    return _run


def test_dedup_report(run_dedup_module):
    module = run_dedup_module({"sample_java.dedup.json": DEDUP_JSON})

    data = module.dedup_data["sample_java"]
    assert data["dup_rate"] == pytest.approx(0.25)
    assert data["clusterfactor"] == pytest.approx(1.33)
    assert data["reads_removed"] == 5
    assert data["mapped_after_dedup"] == 15
    assert report.software_versions["DeDup"] == {"DeDup": ["0.13.0"]}


def test_dedup_rs_report(run_dedup_module):
    """A dedup-rs report is found and parsed like a DeDup report; its version is listed as dedup-rs."""
    module = run_dedup_module({"sample_rust.dedup.json": DEDUP_RS_JSON})

    data = module.dedup_data["sample_rust"]
    assert data["dup_rate"] == pytest.approx(0.25)
    assert data["clusterfactor"] == pytest.approx(1.33)
    assert data["reads_removed"] == 5
    assert data["mapped_after_dedup"] == 15
    assert report.software_versions["DeDup"] == {"dedup-rs": ["1.0.0"]}


def test_dedup_and_dedup_rs_reports_together(run_dedup_module):
    module = run_dedup_module(
        {
            "sample_java.dedup.json": DEDUP_JSON,
            "sample_rust.dedup.json": DEDUP_RS_JSON,
        }
    )

    assert set(module.dedup_data) == {"sample_java", "sample_rust"}
    assert module.dedup_data["sample_java"] == module.dedup_data["sample_rust"]
    assert report.software_versions["DeDup"] == {"DeDup": ["0.13.0"], "dedup-rs": ["1.0.0"]}


def test_json_of_another_tool_is_ignored(run_dedup_module):
    with pytest.raises(ModuleNoSamplesFound):
        run_dedup_module({"other.json": report_json("other-tool", "1.0.0", "other.bam")})
