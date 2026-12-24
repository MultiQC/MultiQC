import pytest

from multiqc.modules.pairtools.utils import read_stats_from_file

FLAT_KEYS = [
    "total",
    "total_unmapped",
    "total_single_sided_mapped",
    "total_mapped",
    "total_dups",
    "total_nodups",
    "cis",
    "trans",
]


@pytest.mark.parametrize(
    "total,expected",
    [
        (0, set()),  # empty library
        (10, {"frac_unmapped", "frac_single_sided_mapped", "frac_mapped", "frac_dups"}),  # nothing mapped
    ],
)
def test_zero_denominators_leave_out_percentages(total, expected):
    counts = dict.fromkeys(FLAT_KEYS, 0)
    counts["total"] = counts["total_unmapped"] = total

    stats = read_stats_from_file([f"{key}\t{value}\n" for key, value in counts.items()])

    assert stats is not None
    assert {key for key in stats if key.startswith("frac_")} == expected
