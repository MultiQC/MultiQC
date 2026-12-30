import pytest

from multiqc import report
from multiqc.modules.damageprofiler import MultiqcModule
from multiqc.utils.testing import data_dir


@pytest.fixture
def module():
    report.reset()
    report.analysis_files = [data_dir() / "modules" / "damageprofiler" / "damageprofiler-rs_v1.0.0"]
    report.search_files(["damageprofiler"])
    return MultiqcModule()


def test_damageprofiler_rs_threeprime_substitution(module):
    """The 3' end shows G>A for double-stranded and C>T for single-stranded libraries."""
    assert module.threepGtoAfreq_data["JK2782"][0] == pytest.approx(0.158103, abs=1e-6)
    assert module.threepCtoTfreq_data["I20653"][0] == pytest.approx(0.093168, abs=1e-6)
    assert set(module.threepCtoTfreq_data) == {"I20653"}
    assert "I20653" not in module.threepGtoAfreq_data


def test_damageprofiler_rs_values(module):
    assert module.fivepCtoTfreq_data["JK2782"][0] == pytest.approx(0.138790, abs=1e-6)
    assert sum(module.lgdist_fw_data["JK2782"].values()) + sum(module.lgdist_rv_data["JK2782"].values()) == 1197
    assert module.summary_metrics_data["JK2782"]["median"] == 74
    assert module.summary_metrics_data["no_reads"] == {}
    assert report.software_versions["DamageProfiler"] == {"damageprofiler-rs": ["1.0.0"]}


def test_damageprofiler_rs_standard_input_is_named_after_folder(module):
    assert "JK2782_half" in module.summary_metrics_data
