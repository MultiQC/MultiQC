import pytest

from multiqc.modules.star.star import parse_star_report
from multiqc.utils import testing


@pytest.mark.parametrize(
    ("relative_path", "too_short", "other"),
    [
        ("v2.7.1a/Log.final.out", 15_121_882, 23_111),
        ("older_logs/SRR1067503_1_trimmedLog.final.out", 3_154_220, 1_758_791),
    ],
    ids=["reported-counts", "legacy-percentages"],
)
def test_unmapped_read_counts(relative_path: str, too_short: int, other: int):
    path = testing.data_dir() / "modules/star" / relative_path
    data = parse_star_report(path.read_text())

    assert data is not None
    assert data["unmapped_mismatches"] == 0
    assert data["unmapped_tooshort"] == too_short
    assert data["unmapped_other"] == other
