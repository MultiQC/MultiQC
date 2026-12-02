from pathlib import Path

from multiqc import get_module_data, parse_logs, report
from multiqc.plots.bargraph import BarPlot
from multiqc.types import Anchor


def test_paired_summary_keeps_raw_mate_counts(data_dir: Path):
    path = data_dir / "modules/hisat2/v2.1.0/examp_hisat2_newSummary-PE.txt"
    parse_logs(path, run_modules=["hisat2"], strict=True, no_version_check=True)

    plot = report.plot_by_id[Anchor("hisat2_pe_plot")]
    assert isinstance(plot, BarPlot)
    plotted = {cat.name: cat.data[0] for cat in plot.datasets[0].cats}
    assert plotted["PE one mate mapped uniquely"] == 13
    assert sum(plotted.values()) == 1000

    (sample,) = get_module_data(module="hisat2").values()
    assert sample["unpaired_total"] == 320
    assert sample["unpaired_aligned_none"] == 276
    assert sample["unpaired_aligned_one"] == 26
    assert sample["unpaired_aligned_multi"] == 18
