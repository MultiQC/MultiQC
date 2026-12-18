import pytest

from multiqc import config, report, reset
from multiqc.modules.picard import MultiqcModule
from multiqc.utils import testing


@pytest.fixture
def parse_mark_duplicates(monkeypatch):
    reset()

    def parse(filename: str, merge: bool = True) -> dict:
        path = testing.data_dir() / "modules/picard/MarkDuplicates" / filename
        config.preserve_module_raw_data = True
        monkeypatch.setattr(config, "picard_config", {"markdups_merge_multiple_libraries": merge}, raising=False)
        report.analysis_files = [path]
        report.search_files(["picard"])
        module = MultiqcModule(tools=["MarkDuplicates"])
        assert module.saved_raw_data is not None
        return module.saved_raw_data["multiqc_picard_dups"]

    yield parse
    reset()


def test_mark_duplicates_merges_all_libraries(parse_mark_duplicates):
    stats = parse_mark_duplicates("NRS_ASCL1_KO_R1.mLb.mkD.MarkDuplicates.metrics.txt")["NRS_ASCL1_KO_R1"]
    assert stats["READ_PAIRS_EXAMINED"] == 49_163_213
    assert stats["READ_PAIR_DUPLICATES"] == 14_788_867
    assert stats["PERCENT_DUPLICATION"] == pytest.approx(0.30234054441052927, abs=1e-9, rel=0)


def test_mark_duplicates_can_keep_libraries_separate(parse_mark_duplicates):
    stats = parse_mark_duplicates("NRS_ASCL1_KO_R1.mLb.mkD.MarkDuplicates.metrics.txt", merge=False)
    assert {name: row["READ_PAIRS_EXAMINED"] for name, row in stats.items()} == {
        "NRS_ASCL1_KO_R1 - NRS_ASCL1_KO_R1_T1": 16_502_510,
        "NRS_ASCL1_KO_R1 - NRS_ASCL1_KO_R1_T3": 16_352_125,
        "NRS_ASCL1_KO_R1 - NRS_ASCL1_KO_R1_T2": 16_308_578,
    }


def test_mark_duplicates_ignores_repeated_table_header(parse_mark_duplicates):
    stats = parse_mark_duplicates("Example_101_102.metrics")
    (row,) = stats.values()
    assert row["READ_PAIRS_EXAMINED"] == 438_650_952 + 337_047_583


def test_mark_duplicates_skipped_report_does_not_leak_into_next(parse_mark_duplicates, tmp_path):
    data_dir = testing.data_dir() / "modules/picard/MarkDuplicates"
    zero_reads = (data_dir / "SRR1067503_1.fastq.gz_bowtie_srtd.bam_picardDupMetrics.txt").read_text()
    zero_reads = zero_reads.replace("Unknown Library\t17810525\t0\t", "Unknown Library\t0\t0\t")
    valid = (data_dir / "SRR1067500_1.fastq.gz_bowtie_srtd.bam_picardDupMetrics.txt").read_text()
    concatenated = tmp_path / "concatenated.metrics.txt"
    concatenated.write_text(zero_reads + valid)

    stats = parse_mark_duplicates(str(concatenated))
    assert list(stats) == ["SRR1067500_1"]
    assert stats["SRR1067500_1"]["LIBRARY"] == "Unknown Library"
    assert stats["SRR1067500_1"]["PERCENT_DUPLICATION"] == 0.160307
