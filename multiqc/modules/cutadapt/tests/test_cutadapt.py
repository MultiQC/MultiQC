import pytest

from multiqc import report, reset
from multiqc.modules.cutadapt import MultiqcModule
from multiqc.utils import testing


def test_json_trimming_histogram_includes_matches_with_errors():
    path = testing.data_dir() / "modules/cutadapt/v4.4/issue_1933/cutadapt.json"
    reset()
    try:
        report.analysis_files = [path]
        report.search_files(["cutadapt"])
        module = MultiqcModule()
        counts = module.cutadapt_length_counts["3"]["C_MINUS_S3"]
        obs_exp = module.cutadapt_length_obsexp["3"]["C_MINUS_S3"]

        # Both mates have only error-free matches in the 6 bp bin.
        assert counts[6] == 4416
        assert obs_exp[6] == pytest.approx(4416 / 19122.5)
        # The 10 bp bin also has 14 R1 and 6 R2 matches with one error.
        assert counts[10] == 184
        assert obs_exp[10] == pytest.approx(184 / 74.7)
    finally:
        reset()
