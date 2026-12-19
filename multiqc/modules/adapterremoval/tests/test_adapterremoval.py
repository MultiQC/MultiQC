import shutil

import pytest

from multiqc import report, reset
from multiqc.modules.adapterremoval import MultiqcModule
from multiqc.modules.adapterremoval.v3 import clean_version
from multiqc.utils import testing

V2_SETTINGS = testing.data_dir() / "modules/adapterremoval/single_end/se.settings"
V3_JSON = testing.data_dir() / "modules/adapterremoval/v3_paired_end_merged/SRR651031.json"


@pytest.fixture(autouse=True)
def reset_multiqc_state():
    reset()
    yield
    reset()


def run_module(path) -> MultiqcModule:
    report.analysis_files = [path]
    report.search_files(["adapterremoval"])
    return MultiqcModule()


def test_v2_and_v3_together(tmp_path):
    shutil.copy(V2_SETTINGS, tmp_path)
    shutil.copy(V3_JSON, tmp_path)
    module = run_module(tmp_path)

    assert set(module.adapter_removal_data) == {"se.settings", "SRR651031"}
    assert set(report.plot_by_id["adapterremoval_retained_plot"].datasets[0].samples) == {"se.settings", "SRR651031"}
    assert [version for _, version in module.versions["Adapter Removal"]] == ["2.2.0", "3.0.0"]


def test_v3_invalid_json(tmp_path):
    (tmp_path / "broken.json").write_text(V3_JSON.read_text()[:-20])

    with pytest.raises(ValueError, match=r"broken\.json"):
        run_module(tmp_path)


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
