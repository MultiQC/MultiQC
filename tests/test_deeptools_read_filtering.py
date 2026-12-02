from pathlib import Path

import pytest

from multiqc import parse_logs, report
from multiqc.plots.violin import ViolinPlot
from multiqc.types import Anchor, ColumnKey, SampleGroup


def test_read_filtering_table_shows_below_mapq(data_dir: Path):
    path = data_dir / "modules/deeptools/estimateReadFiltering.txt"
    parse_logs(path, run_modules=["deeptools"], strict=True, no_version_check=True)

    plot = report.plot_by_id[Anchor("deeptools_estimate_read_filtering_table")]
    assert isinstance(plot, ViolinPlot)
    (section,) = plot.datasets[0].dt.section_by_id.values()
    (row,) = section.rows_by_sgroup[SampleGroup("bwameth_se.pbat")]
    assert row.data[ColumnKey("pct_Aligned")].raw == pytest.approx(100 * 46192726 / 71373361)
    assert row.data[ColumnKey("pct_MAPQ")].raw == pytest.approx(100 * 5163035.6 / 71373361)
