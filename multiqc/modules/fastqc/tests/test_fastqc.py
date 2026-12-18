from pathlib import Path

import pytest

from multiqc import report
from multiqc.modules.fastqc import MultiqcModule

FASTQC_HEADER = "##FastQC\t0.12.1"
FALCO_1_HEADER = "##Falco\t1.2.5"
# Falco 2.x separates the tool name and the version with a space instead of a tab
FALCO_2_HEADER = "##Falco 2.0.4"


def run_module(tmp_path: Path, headers: list[str]) -> MultiqcModule:
    for i, header in enumerate(headers):
        (tmp_path / f"sample{i}_fastqc_data.txt").write_text(
            f"{header}\n"
            ">>Basic Statistics\tpass\n"
            "#Measure\tValue\n"
            f"Filename\tsample{i}.fastq.gz\n"
            "Total Sequences\t4\n"
            "Sequence length\t2\n"
            "%GC\t50\n"
            ">>END_MODULE\n"
        )
    report.reset()
    report.analysis_files = [str(tmp_path)]
    report.search_files(["fastqc"])
    return MultiqcModule()


@pytest.mark.parametrize(
    ("headers", "name", "anchor", "versions"),
    [
        ([FASTQC_HEADER], "FastQC", "fastqc", {"FastQC": {"FastQC": ["0.12.1"]}}),
        ([FALCO_1_HEADER], "Falco", "falco", {"Falco": {"Falco": ["1.2.5"]}}),
        ([FALCO_2_HEADER], "Falco", "falco", {"Falco": {"Falco": ["2.0.4"]}}),
        ([FALCO_1_HEADER, FALCO_2_HEADER], "Falco", "falco", {"Falco": {"Falco": ["1.2.5", "2.0.4"]}}),
        (
            [FASTQC_HEADER, FALCO_2_HEADER],
            "FastQC / Falco",
            "fastqc",
            {"FastQC": {"FastQC": ["0.12.1"], "Falco": ["2.0.4"]}},
        ),
    ],
)
def test_tool_and_version_from_header(tmp_path, headers, name, anchor, versions):
    module = run_module(tmp_path, headers)

    assert module.name == name
    assert module.anchor == anchor
    assert report.software_versions == versions
