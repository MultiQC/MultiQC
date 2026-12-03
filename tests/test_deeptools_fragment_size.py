from pathlib import Path

from multiqc import parse_logs, report


def test_fragment_size_summary_preserves_fractional_metrics(data_dir: Path):
    path = data_dir / "modules/deeptools/bamPEFragmentSize_table.txt"
    parse_logs(path, run_modules=["deeptools"], strict=True, no_version_check=True)

    data = report.saved_raw_data["deeptools_frag_size_table"]
    paired = data["dnmt1MUT_mat2aMUT_1_RGi"]
    assert paired["Frag. Sampled"] == 15504
    assert paired["Frag. Len. Std."] == 0.175975291035

    single = data["bwameth_se.pbat"]
    assert single["Reads Sampled"] == 51142
    assert single["Read Len. Mean"] == 98.0356654022
    assert "Frag. Len. Mean" not in single
