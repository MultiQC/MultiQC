from multiqc import config, get_general_stats_data, report
from multiqc.modules.picard.picard import MultiqcModule
from multiqc.types import ColumnKey, SectionKey

REPORT_HEADER = (
    "# CollectQualityYieldMetrics\n"
    "## METRICS CLASS\tpicard.analysis.QualityYieldMetrics\n"
    "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\t"
    "Q20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\tQ20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD\n"
)


def test_picard_quality_yield_metrics_q30(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "preserve_module_raw_data", True)
    (tmp_path / "sample.txt").write_text(REPORT_HEADER + "10\t8\t10\t100\t80\t90\t75\t60\t50\t160\t120\n")
    (tmp_path / "empty.txt").write_text(REPORT_HEADER + "0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n")

    report.analysis_files = [tmp_path]
    report.search_files(["picard"])
    module = MultiqcModule()

    headers = report.general_stats_headers[SectionKey("picard")]
    assert headers[ColumnKey("PCT_Q30_BASES")]["hidden"] is True
    stats = get_general_stats_data()
    assert stats["sample"]["Picard: QualityYieldMetrics.TOTAL_READS"] == 10
    assert stats["sample"]["Picard: QualityYieldMetrics.PCT_Q30_BASES"] == 60
    assert stats["empty"].get("Picard: QualityYieldMetrics.PCT_Q30_BASES") is None
    assert module.saved_raw_data is not None
    raw_data = module.saved_raw_data["multiqc_picard_QualityYieldMetrics"]
    assert raw_data["sample"]["Q30_BASES"] == 60
    assert "PCT_Q30_BASES" not in raw_data["sample"]


def test_picard_quality_yield_metrics_q30_merged(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "table_sample_merge", {"L1": "_1", "L2": "_2"})
    (tmp_path / "sample_1.txt").write_text(REPORT_HEADER + "10\t8\t10\t100\t80\t90\t75\t60\t50\t160\t120\n")
    (tmp_path / "sample_2.txt").write_text(REPORT_HEADER + "90\t75\t10\t900\t750\t810\t680\t270\t225\t850\t720\n")

    report.analysis_files = [tmp_path]
    report.search_files(["picard"])
    MultiqcModule()

    assert get_general_stats_data("sample")["Picard: QualityYieldMetrics.PCT_Q30_BASES"] == 33
