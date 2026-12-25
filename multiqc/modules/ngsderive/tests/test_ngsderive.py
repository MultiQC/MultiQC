import pytest

from multiqc import config, report, validation
from multiqc.modules.ngsderive.ngsderive import MultiqcModule


@pytest.fixture(autouse=True)
def reset():
    config.reset()
    report.reset()
    validation.reset()
    yield
    report.reset()
    config.reset()
    validation.reset()


def test_strandedness_v4_read_group_column(tmp_path, caplog):
    """ngsderive v4 default strandedness output with ReadGroup column uses the overall row."""
    strandedness_file = tmp_path / "test.strandedness.txt"
    strandedness_file.write_text(
        "File\tReadGroup\tTotalReads\tForwardPct\tReversePct\tPredicted\n"
        "test.rna.paired_end.sorted.bam\toverall\t344\t87.21%\t12.79%\tStranded-Forward\n"
        "test.rna.paired_end.sorted.bam\trg1\t300\t95.0%\t5.0%\tStranded-Forward\n"
        "test.rna.paired_end.sorted.bam\trg2\t44\t34.09%\t65.91%\tInconclusive\n"
    )

    config.strict = True
    report.analysis_files = [strandedness_file]
    report.search_files(["ngsderive"])

    with caplog.at_level("WARNING", logger="multiqc.modules.ngsderive.ngsderive"):
        module = MultiqcModule()

    assert "Could not easily detect delimiter" not in caplog.text
    assert list(module.strandedness) == ["test.rna.paired_end"]

    values = {}
    for rows_by_sample in report.general_stats_data.values():
        for rows in rows_by_sample.values():
            for row in rows:
                values.update({str(key): value for key, value in row.data.items()})

    assert values["predicted"] == "Stranded-Forward"
    assert values["forward"] == 87.21
    assert values["reverse"] == 12.79
