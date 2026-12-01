from multiqc import report, reset
from multiqc.modules.picard import MultiqcModule
from multiqc.plots.bargraph import BarPlot
from multiqc.utils import testing


def test_rrbs_converted_base_counts():
    path = testing.data_dir() / "modules/picard/RrbsSummaryMetrics/example1.rrbsMetrics_summary_metrics"
    reset()
    try:
        report.analysis_files = [path]
        report.search_files(["picard"])
        MultiqcModule(tools=["RrbsSummaryMetrics"])
        plot = report.plot_by_id["picard_rrbs_converted_bases_plot"]
        assert isinstance(plot, BarPlot)

        for group, converted, unconverted in (
            ("CpG", 13_766_627, 9_808_461),
            ("Non-CpG", 113_945_531, 620_765),
        ):
            dataset = next(dataset for dataset in plot.datasets if dataset.dconfig["name"] == group)
            index = dataset.samples.index("BN-10")
            values = {category.name: category.data[index] for category in dataset.cats}
            assert values == {
                "Converted Bases (Unmethylated)": converted,
                "Unconverted Bases (Methylated)": unconverted,
            }
    finally:
        reset()
