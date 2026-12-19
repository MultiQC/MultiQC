from multiqc import config, report, reset
from multiqc.modules.bcftools import MultiqcModule
from multiqc.utils import testing


def test_split_by_id_preserves_known_and_novel_stats():
    path = testing.data_dir() / "modules/bcftools/issue_1832/bcftools_stats_output.txt"
    reset()
    try:
        config.preserve_module_raw_data = True
        report.analysis_files = [path]
        report.search_files(["bcftools"])
        module = MultiqcModule()
        assert module.saved_raw_data is not None
        stats = module.saved_raw_data["multiqc_bcftools_stats"]

        assert {name: row["number_of_records"] for name, row in stats.items()} == {
            "testvcf (known)": 4_633_169,
            "testvcf (novel)": 228_016,
        }
    finally:
        reset()
