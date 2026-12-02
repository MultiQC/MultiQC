from pathlib import Path

import pytest

from multiqc import get_general_stats_data, parse_logs, report
from multiqc.plots.linegraph import LinePlot
from multiqc.types import Anchor


def test_insert_size_histogram_shows_read_fractions(data_dir: Path):
    path = data_dir / "modules/qualimap/bam_qc/A1/raw_data_qualimapReport/insert_size_histogram.txt"
    parse_logs(path, run_modules=["qualimap"], strict=True, no_version_check=True)

    plot = report.plot_by_id[Anchor("qualimap_insert_size")]
    assert isinstance(plot, LinePlot)
    (line,) = plot.datasets[0].lines
    fractions = dict(line.pairs)
    # A1 has 13,205 observations with a positive insert size, 132 at 180 bp.
    assert fractions[180] == pytest.approx(132 / 13205)
    assert sum(fractions.values()) == pytest.approx(1)
    assert get_general_stats_data("A1")["QualiMap: BamQC.median_insert_size"] == 196
