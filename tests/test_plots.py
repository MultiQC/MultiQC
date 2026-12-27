import math
import multiprocessing
import platform
from typing import Any
from unittest.mock import patch

import numpy as np
import pytest
from bs4 import BeautifulSoup

from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule, SampleGroupingConfig
from multiqc.core.exceptions import RunError
from multiqc.core.update_config import ClConfig, update_config
from multiqc.plots import bargraph, box, heatmap, linegraph, scatter, table, violin
from multiqc.plots.linegraph import LinePlotConfig, Series
from multiqc.plots.plot import (
    BaseDataset,
    BatchExportProcess,
    ExportProcess,
    Plot,
    is_running_under_rosetta,
)
from multiqc.plots.table_object import ColumnDict, InputRow, render_html
from multiqc.types import Anchor, ColumnKey, SampleGroup, SampleName, SectionKey
from multiqc.validation import ModuleConfigValidationError


@pytest.fixture(autouse=True)
def reset_config():
    """Reset config state during tests that modify global config."""
    original_boxplot_boxpoints = config.boxplot_boxpoints
    original_box_min_threshold_no_points = config.box_min_threshold_no_points
    original_box_min_threshold_outliers = config.box_min_threshold_outliers
    original_development = config.development
    original_export_plots = config.export_plots
    original_export_plot_formats = getattr(config, "export_plot_formats", None)
    original_strict = config.strict
    original_custom_plot_config = config.custom_plot_config.copy() if hasattr(config, "custom_plot_config") else {}
    yield
    config.boxplot_boxpoints = original_boxplot_boxpoints
    config.box_min_threshold_no_points = original_box_min_threshold_no_points
    config.box_min_threshold_outliers = original_box_min_threshold_outliers
    config.development = original_development
    config.export_plots = original_export_plots
    if original_export_plot_formats is not None:
        config.export_plot_formats = original_export_plot_formats
    elif hasattr(config, "export_plot_formats"):
        delattr(config, "export_plot_formats")
    config.strict = original_strict
    config.custom_plot_config = original_custom_plot_config


def _verify_rendered(plot) -> Plot:
    assert isinstance(plot, Plot)
    plot.add_to_report(module_anchor=Anchor("test"), section_anchor=Anchor("test"))
    assert len(report.plot_data) == 1
    assert plot.id in report.plot_data
    return plot


############################################
# Normal plot tests first, no special cases.


def test_barplot():
    _verify_rendered(
        bargraph.plot(
            {
                "Sample0": {},
                "Sample1": {"Cat1": 1},
                "Sample2": {"Cat1": 1, "Cat2": 1},
                "Sample3": {"Cat1": 1, "Cat2": 1, "Cat3": 1},
            },
            ["Cat1", "Cat2"],
            bargraph.BarPlotConfig(id="bargraph", title="Test: Bar Graph"),
        )
    )


def test_linegraph():
    dataset = {
        "Sample0": {},
        "Sample1": {0: 1, 1: 1},
        "Sample2": {0: 1, 1: 1, 2: 1},
    }
    plot = _verify_rendered(
        linegraph.plot(
            dataset,
            linegraph.LinePlotConfig(id="linegraph", title="Test: Line Graph"),
        )
    )

    assert len(report.plot_data[plot.anchor]["datasets"][0]["lines"][0]["pairs"]) == 2
    assert len(report.plot_data[plot.anchor]["datasets"][0]["lines"][1]["pairs"]) == 3


@pytest.mark.parametrize(
    "value,expected",
    [
        (12, "12"),
        (12.0, "12"),
        (1234.0, "1,234"),
        (0.4492, "0.4492"),
        (-0.7, "-0.7"),
        (2.56, "2.56"),
        (-0.0065, "-0.0065"),
        (1234.5678, "1235"),
        (12345.678, "12,346"),
        (float("inf"), "inf"),
        (float("-inf"), "-inf"),
        (float("nan"), "nan"),
        (None, "N/A"),
        ("abc", "abc"),
    ],
)
def test_fmt_value_for_llm(value, expected):
    assert BaseDataset.fmt_value_for_llm(value) == expected


def test_linegraph_ai_prompt_keeps_fractional_values():
    plot = linegraph.plot(
        {"Sample1": {0: 0.4492, 1: -0.7}},
        linegraph.LinePlotConfig(id="linegraph_ai", title="Test: Line Graph AI"),
    )
    assert isinstance(plot, Plot)
    prompt = plot.format_for_ai_prompt()
    assert "0: 0.4492, 1: -0.7" in prompt


def test_table():
    _verify_rendered(
        table.plot(
            data={
                "sample1": {"x": 1, "y": 2},
                "sample2": {"x": 3, "y": 4},
            },
            headers={"x": {"title": "Metric X"}},
            pconfig=table.TableConfig(id="table", title="Table"),
        )
    )


@pytest.mark.parametrize(
    "cfg",
    [ClConfig(template="simple"), ClConfig(make_pdf=True), ClConfig(cl_config=["make_pdf: true"])],
    ids=["simple", "pdf", "pdf-config"],
)
def test_static_table_column_visibility(cfg):
    update_config(cfg=cfg)
    config.table_columns_visible = {"First": False, "Second": {"score": True}}
    plot = table.plot_with_sections(
        data={
            SectionKey("first"): {
                "group": [InputRow(SampleName("total"), {"score": 91})],
                "hidden_only": {"score": 93},
            },
            SectionKey("second"): {
                "group": [
                    InputRow(SampleName("total"), {"score": 5, "count": 2, "extra": 92}),
                    InputRow(SampleName("part"), {"score": 3}),
                ]
            },
        },
        headers={
            SectionKey("first"): {ColumnKey("score"): {"namespace": "First", "title": "Old score"}},
            SectionKey("second"): {
                ColumnKey("score"): {"namespace": "Second", "title": "Score", "hidden": True},
                ColumnKey("extra"): {"hidden": True},
                ColumnKey("count"): {"title": "Count"},
            },
        },
        pconfig=table.TableConfig(
            id="stats", title="Stats", save_file=True, raw_data_fn="stats", defaultsort=[{"column": "Count"}]
        ),
    )
    assert isinstance(plot, Plot)
    with patch.object(report, "write_data_file") as write:
        html, modal = render_html(plot.datasets[0].dt, plot.anchor, Anchor("test"), Anchor("test"))

    soup = BeautifulSoup(html, "html.parser")
    assert [th.text for th in soup.select("thead th")] == ["Sample Name", "Score", "Count"]
    assert [s.text for s in soup.select(".th-sample-name")] == ["total", "part"]
    assert [[td.text for td in tr.select("td")] for tr in soup.select("tbody tr")] == [["5", "2"], ["3", ""]]
    assert soup.select_one('table[data-sortlist=""]')
    assert "column-hidden" not in html
    assert not modal
    write.assert_any_call(
        {
            "total": {"first-score": 91, "second-score": 5, "extra": 92, "count": 2},
            "part": {"second-score": 3},
            "hidden_only": {"first-score": 93},
        },
        "stats",
    )


@pytest.mark.parametrize("simple", [True, False])
def test_table_all_columns_hidden(simple):
    config.simple_output = simple
    config.plots_force_flat = True
    config.table_columns_visible = {"stats": False}
    data = {"sample": {"x": 7, "y": 8}}
    plot = table.plot(data, pconfig=table.TableConfig(id="stats", title="Stats", save_file=True, raw_data_fn="stats"))
    assert isinstance(plot, Plot)
    with patch.object(report, "write_data_file") as write:
        html, modal = render_html(plot.datasets[0].dt, plot.anchor, Anchor("test"), Anchor("test"))
    write.assert_any_call(data, "stats")
    if simple:
        assert not html
        assert not modal
    else:
        # Flat plots can still be embedded in interactive reports.
        soup = BeautifulSoup(html, "html.parser")
        assert [td.text for td in soup.select("td.column-hidden")] == ["7", "8"]
        controls = BeautifulSoup(modal, "html.parser").select("input.mqc_table_col_visible")
        assert len(controls) == 2
        assert not any(control.has_attr("checked") for control in controls)


def test_table_escapes_sample_names_and_values():
    """Sample names and cell values come from tool output, so must not inject HTML."""
    payload = "<img src=x onerror=alert(1)>"
    plot = table.plot(
        data={f"{payload}.fastq.gz": {"x": payload}},
        headers={"x": {"title": "Metric X"}},
        pconfig=table.TableConfig(id="table_xss", title="Table"),
    )
    assert isinstance(plot, Plot)
    html, _ = render_html(
        plot.datasets[0].dt,
        violin_anchor=Anchor("violin_xss"),
        module_anchor=Anchor("test"),
        section_anchor=Anchor("test"),
    )
    assert payload not in html
    assert "&lt;img src=x onerror=alert(1)&gt;" in html


def test_table_color_scale_skips_non_finite_values():
    plot = table.plot(
        data={
            "s1": {"x": 1.5, "y": -2.0},
            "s2": {"x": float("inf"), "y": float("-inf")},
            "s3": {"x": float("nan"), "y": 3},
        },
        pconfig=table.TableConfig(id="table_inf", title="Table"),
    )
    assert isinstance(plot, Plot)
    (section,) = plot.datasets[0].dt.section_by_id.values()
    columns = section.column_by_key
    assert (columns[ColumnKey("x")].dmin, columns[ColumnKey("x")].dmax) == (0, 1.5)
    assert (columns[ColumnKey("y")].dmin, columns[ColumnKey("y")].dmax) == (-2.0, 3)


@pytest.mark.parametrize(
    ("value", "expected"),
    [(np.int64(3), 3), (np.int32(3), 3), (np.uint64(3), 3), (np.float32(0.5), 0.5), (np.bool_(True), 1.0)],
)
def test_table_numpy_scalar_values(value, expected):
    """Numpy scalars behave like the matching Python types instead of dropping the column."""
    plot = table.plot(
        data={"sample1": {"x": value, "y": 1}}, pconfig=table.TableConfig(id="table_numpy", title="Table")
    )
    assert isinstance(plot, Plot)
    dt = plot.datasets[0].dt
    assert [col_key for _, col_key, _ in dt.get_headers_in_order()] == ["x", "y"]
    cell = next(iter(dt.section_by_id.values())).rows_by_sgroup[SampleGroup("sample1")][0].data[ColumnKey("x")]
    assert cell.raw == expected
    assert type(cell.raw) is type(expected)


@pytest.mark.parametrize("value", [np.datetime64("2020-01-01T00:00:00.000000000"), np.timedelta64(5, "ns")])
def test_input_row_drops_numpy_time_values(value):
    assert InputRow(sample=SampleName("s1"), data={"x": value}).data == {}


@pytest.mark.parametrize(
    "value", [np.int64(2), np.float32(1.5), np.float64(1.5), np.bool_(True)], ids=lambda v: type(v).__name__
)
@pytest.mark.parametrize(
    "make_plot",
    [
        lambda v: linegraph.plot({"s1": {v: v}}, {"id": "np_line", "title": "t"}),
        lambda v: scatter.plot({"s1": {"x": v, "y": v}}, {"id": "np_scatter", "title": "t"}),
        lambda v: bargraph.plot({"s1": {"a": v}}, None, {"id": "np_bar", "title": "t"}),
        lambda v: box.plot({"s1": [v, v]}, {"id": "np_box", "title": "t"}),
        lambda v: violin.plot({"s1": {"a": v}}, None, {"id": "np_violin", "title": "t"}),
        lambda v: heatmap.plot([[v]], ["a"], ["b"], {"id": "np_heatmap", "title": "t"}),
    ],
    ids=["line", "scatter", "bar", "box", "violin", "heatmap"],
)
def test_plots_numpy_scalar_values(make_plot, value):
    """Numpy scalars give the same plot as the matching Python values."""
    expected = make_plot(value.item()).model_dump(mode="json")["datasets"]
    report.reset()
    assert _verify_rendered(make_plot(value)).model_dump(mode="json")["datasets"] == expected


def test_general_stats_grouping_numpy_scalar_values():
    """Merged rows of grouped samples average and sum numpy scalars instead of counting them as 0."""
    module = BaseMultiqcModule(name="Test", anchor=Anchor("test"))
    data: dict[str | SampleName, dict[str | ColumnKey, Any]] = {
        "s1": {"x": np.int64(2), "n": np.int64(1)},
        "s2": {"x": np.float32(4), "n": np.int64(3)},
    }
    rows = module.group_samples_and_average_metrics(
        data,
        SampleGroupingConfig(
            explicit_groups={"g": ["s1", "s2"]}, cols_to_average=[ColumnKey("x")], cols_to_sum=[ColumnKey("n")]
        ),
    )
    assert rows[SampleGroup("g")][0].data == {"x": 3.0, "n": 4.0}


def test_table_cond_formatting_precedence():
    """Conditional formatting precedence is defaults < module (column header) < user config."""

    def render():
        plot = table.plot(
            data={"sample": {"status": "OK"}},
            headers={
                "status": {
                    "title": "Status",
                    "cond_formatting_rules": {"module_ok": [{"s_eq": "OK"}]},
                    "cond_formatting_colours": [{"module_ok": "#123456"}],
                }
            },
            pconfig=table.TableConfig(id="cond_formatting", title="Table"),
        )
        assert isinstance(plot, Plot)
        html, _ = render_html(plot.datasets[0].dt, Anchor("violin"), Anchor("test"), Anchor("test"))
        return html

    # The default `pass` rule also matches "ok"
    html = render()
    assert "#123456" in html
    assert "#5cb85c" not in html

    config.update({"table_cond_formatting_rules": {"all_columns": {"pass": [{"s_eq": "ok"}]}}})
    html = render()
    assert "#5cb85c" in html
    assert "#123456" not in html


def test_violin():
    _verify_rendered(
        violin.plot(
            data={"sample1": {"x": 1, "y": 2}, "sample2": {"x": 3, "y": 4}},
            headers={"x": {"title": "Metric X"}},
            pconfig=table.TableConfig(id="violin", title="Violin"),
        )
    )


def test_heatmap():
    _verify_rendered(
        heatmap.plot(
            data=[[1, 2], [3, 4]],
            xcats=["Cat1", "Cat2"],
            ycats=["Sample1", "Sample2"],
            pconfig=heatmap.HeatmapConfig(id="heatmap", title="Heatmap"),
        )
    )


@pytest.mark.parametrize(
    ("missing_color", "expected"),
    [(None, None), ("#999999", "#999999"), ("#99999980", "rgba(153, 153, 153, 0.502)")],
)
def test_heatmap_missing_color(missing_color, expected):
    """
    Cells without a value are drawn in the missing color on a layer under the data.
    """
    data: list[list[int | None]] = [[1, None], [3, 4]]
    plot = _verify_rendered(
        heatmap.plot(
            data=data,
            xcats=["Cat1", "Cat2"],
            ycats=["Sample1", "Sample2"],
            pconfig=heatmap.HeatmapConfig(id="heatmap", title="Heatmap", missing_color=missing_color),
        )
    )
    assert report.plot_data[plot.anchor]["datasets"][0]["missing_color"] == expected
    traces = plot.get_figure(0).data
    if expected is None:
        assert len(traces) == 1
    else:
        missing, values = traces
        assert [list(row) for row in missing.z] == [[None, 0], [None, None]]
        assert {color for _, color in missing.colorscale} == {expected}
        assert [list(row) for row in values.z] == data


@pytest.mark.parametrize(
    ("samples_axis", "subtitle", "order_label"),
    [(True, "3 samples", "Sorted by sample"), (False, None, "Unclustered")],
)
def test_heatmap_labels_follow_whether_an_axis_holds_samples(samples_axis, subtitle, order_label):
    """
    Rows are only counted as samples, and the unclustered order only called sorted by sample, when
    an axis holds samples.
    """
    plot = _verify_rendered(
        heatmap.plot(
            data=[[1, 2, 3], [3, 1, 2], [2, 3, 1]],
            xcats=["A", "B", "C"],
            ycats=["X", "Y", "Z"],
            pconfig=heatmap.HeatmapConfig(
                id="heatmap", title="Heatmap", xcats_samples=samples_axis, ycats_samples=samples_axis
            ),
        )
    )
    assert plot.datasets[0].dconfig.get("subtitle") == subtitle
    buttons = "".join(plot.buttons(flat=False, module_anchor=Anchor("test"), section_anchor=Anchor("test")))
    assert order_label in buttons


def test_heatmap_clustering_produces_reordered_data():
    """
    Test that clustering reorders rows, xcats, and ycats consistently:
    the clustered category labels must match the clustered data order.
    """
    # Design data so that row 0 (A) is most similar to row 2 (C),
    # and col 0 is most similar to col 2, forcing a reorder.
    data = [
        [10, 0, 11],  # A - similar to C
        [0, 10, 0],  # B - different
        [11, 0, 10],  # C - similar to A
    ]
    xcats = ["X1", "X2", "X3"]
    ycats = ["A", "B", "C"]

    plot = _verify_rendered(
        heatmap.plot(
            data=data,
            xcats=xcats,
            ycats=ycats,
            pconfig=heatmap.HeatmapConfig(
                id="heatmap_cluster",
                title="Heatmap Cluster",
                cluster_rows=True,
                cluster_cols=True,
            ),
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]

    # Original data should be unchanged
    assert ds["xcats"] == ["X1", "X2", "X3"]
    assert ds["ycats"] == ["A", "B", "C"]
    assert ds["rows"] == data

    # Clustered versions should exist
    assert ds["rows_clustered"] is not None
    assert ds["xcats_clustered"] is not None
    assert ds["ycats_clustered"] is not None

    # Verify that clustered categories are a permutation of originals
    assert sorted(ds["xcats_clustered"]) == sorted(xcats)
    assert sorted(ds["ycats_clustered"]) == sorted(ycats)

    # The key invariant: looking up a value by its clustered row/col label
    # must return the same value as looking it up in the original data.
    for ci, ycat in enumerate(ds["ycats_clustered"]):
        orig_row_idx = ycats.index(ycat)
        for cj, xcat in enumerate(ds["xcats_clustered"]):
            orig_col_idx = xcats.index(xcat)
            assert ds["rows_clustered"][ci][cj] == data[orig_row_idx][orig_col_idx], (
                f"Mismatch at clustered[{ci}][{cj}] ({ycat}, {xcat}): "
                f"expected {data[orig_row_idx][orig_col_idx]}, got {ds['rows_clustered'][ci][cj]}"
            )


def test_heatmap_clustering_disabled():
    """
    When clustering is disabled, no clustered data should be produced.
    """
    plot = _verify_rendered(
        heatmap.plot(
            data=[[1, 2], [3, 4]],
            xcats=["Cat1", "Cat2"],
            ycats=["Sample1", "Sample2"],
            pconfig=heatmap.HeatmapConfig(
                id="heatmap_no_cluster",
                title="Heatmap No Cluster",
                cluster_rows=False,
                cluster_cols=False,
            ),
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    assert ds["rows_clustered"] is None
    assert ds["xcats_clustered"] is None
    assert ds["ycats_clustered"] is None


def test_heatmap_clustering_rows_only():
    """
    When only row clustering is enabled, xcats should stay in original order.
    """
    data = [
        [10, 0],
        [0, 10],
        [11, 0],
    ]
    xcats = ["X1", "X2"]
    ycats = ["A", "B", "C"]

    plot = _verify_rendered(
        heatmap.plot(
            data=data,
            xcats=xcats,
            ycats=ycats,
            pconfig=heatmap.HeatmapConfig(
                id="heatmap_cluster_rows",
                title="Heatmap Cluster Rows",
                cluster_rows=True,
                cluster_cols=False,
            ),
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    assert ds["rows_clustered"] is not None
    assert ds["ycats_clustered"] is not None
    # xcats should be the same as original when column clustering is disabled
    assert ds["xcats_clustered"] == xcats

    # Verify row label - data consistency
    for ci, ycat in enumerate(ds["ycats_clustered"]):
        orig_row_idx = ycats.index(ycat)
        for cj in range(len(xcats)):
            assert ds["rows_clustered"][ci][cj] == data[orig_row_idx][cj]


def test_heatmap_clustering_cols_only():
    """
    When only column clustering is enabled, ycats should stay in original order.
    """
    data = [
        [10, 0, 11],
        [0, 10, 0],
    ]
    xcats = ["X1", "X2", "X3"]
    ycats = ["A", "B"]

    plot = _verify_rendered(
        heatmap.plot(
            data=data,
            xcats=xcats,
            ycats=ycats,
            pconfig=heatmap.HeatmapConfig(
                id="heatmap_cluster_cols",
                title="Heatmap Cluster Cols",
                cluster_rows=False,
                cluster_cols=True,
            ),
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    assert ds["rows_clustered"] is not None
    assert ds["xcats_clustered"] is not None
    # ycats should be the same as original when row clustering is disabled
    assert ds["ycats_clustered"] == ycats

    # Verify column label - data consistency
    for ci in range(len(ycats)):
        for cj, xcat in enumerate(ds["xcats_clustered"]):
            orig_col_idx = xcats.index(xcat)
            assert ds["rows_clustered"][ci][cj] == data[ci][orig_col_idx]


@pytest.mark.parametrize(
    "method, expected_order",
    [
        ("single", [7, 4, 1, 6, 0, 2, 3, 5]),
        ("complete", [6, 0, 2, 3, 5, 7, 1, 4]),
        ("average", [7, 6, 0, 2, 3, 5, 1, 4]),
        ("weighted", [1, 6, 0, 2, 3, 5, 4, 7]),
    ],
)
def test_heatmap_clustering_tie_order(method, expected_order):
    """
    Discrete values such as pass/warn/fail statuses give many exactly tied distances, so the
    clustered row order depends on how ties are broken: the earliest rows merge first.
    """
    data = [
        [0.25, 0.25, 0.25, 0.25],
        [1.0, 0.25, 0.25, 0.5],
        [0.25, 0.25, 0.25, 0.25],
        [0.25, 0.25, 0.25, 0.25],
        [1.0, 0.25, 1.0, 0.5],
        [0.25, 0.25, 0.25, 0.25],
        [0.5, 0.25, 0.5, 0.25],
        [1.0, 1.0, 1.0, 0.25],
    ]
    ycats = [f"S{i}" for i in range(len(data))]

    plot = _verify_rendered(
        heatmap.plot(
            data=data,
            xcats=["X1", "X2", "X3", "X4"],
            ycats=ycats,
            pconfig=heatmap.HeatmapConfig(
                id=f"heatmap_cluster_ties_{method}",
                title="Heatmap Cluster Ties",
                cluster_rows=True,
                cluster_cols=False,
                cluster_method=method,
            ),
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    assert ds["ycats_clustered"] == [ycats[i] for i in expected_order]


def test_scatter():
    _verify_rendered(
        scatter.plot(
            {"Sample1": [{"x": 1, "y": 2}]},
            scatter.ScatterConfig(id="scatter", title="Scatter", xlab="X", ylab="Y"),
        )
    )


def test_boxplot():
    _verify_rendered(
        box.plot(
            {"Sample1": [1, 2, 3], "Sample2": [4, 5, 6]},
            box.BoxPlotConfig(id="box", title="Box"),
        )
    )


@pytest.mark.parametrize(
    "boxpoints_value",
    ["outliers", "all", "suspectedoutliers", False],
)
def test_boxplot_custom_boxpoints(boxpoints_value):
    """
    Test box plot with custom boxpoints configuration using global config
    """
    config.boxplot_boxpoints = boxpoints_value

    data = {
        "Sample": [
            # Tight distribution with few outliers
            30,
            31,
            32,
            33,
            34,
            35,
            36,
            37,
            38,
            39,
            40,
            # Outliers
            20,
            50,
        ],
    }
    # Test with "all" boxpoints (show all data points)
    plot_all = _verify_rendered(
        box.plot(
            data,  # type: ignore
            box.BoxPlotConfig(id=f"box_{boxpoints_value}", title=f"Box Plot - {boxpoints_value}"),
        )
    )

    plot_data_all = report.plot_data[plot_all.anchor]
    trace_params_all = plot_data_all["datasets"][0]["trace_params"]
    assert trace_params_all["boxpoints"] == boxpoints_value


def test_boxplot_dynamic_boxpoints():
    """
    Test box plot dynamic boxpoints behavior based on sample count
    """
    # Reset config to test dynamic behavior
    config.boxplot_boxpoints = None

    # Test with few samples (should show all points)
    config.box_min_threshold_no_points = 10
    config.box_min_threshold_outliers = 5

    data_few: dict[str, list[int | float]] = {
        "Sample1": [1.0, 2.0, 3.0, 4.0, 5.0],
        "Sample2": [2.0, 3.0, 4.0, 5.0, 6.0],
    }

    plot_few = _verify_rendered(
        box.plot(
            data_few,
            box.BoxPlotConfig(id="box_few_samples", title="Box Plot - Few Samples"),
        )
    )

    plot_data_few = report.plot_data[plot_few.anchor]
    trace_params_few = plot_data_few["datasets"][0]["trace_params"]
    assert trace_params_few["boxpoints"] == "all"

    report.reset()

    # Test with many samples (should show only outliers)
    data_many: dict[str, list[int | float]] = {f"Sample{i}": [1.0, 2.0, 3.0, 4.0, 5.0] for i in range(10)}

    plot_many = _verify_rendered(
        box.plot(
            data_many,
            box.BoxPlotConfig(id="box_many_samples", title="Box Plot - Many Samples"),
        )
    )

    plot_data_many = report.plot_data[plot_many.anchor]
    trace_params_many = plot_data_many["datasets"][0]["trace_params"]
    assert trace_params_many["boxpoints"] == "outliers"

    report.reset()

    # Test with very many samples (should show no points)
    data_very_many: dict[str, list[int | float]] = {f"Sample{i}": [1.0, 2.0, 3.0, 4.0, 5.0] for i in range(15)}

    plot_very_many = _verify_rendered(
        box.plot(
            data_very_many,
            box.BoxPlotConfig(id="box_very_many_samples", title="Box Plot - Very Many Samples"),
        )
    )

    plot_data_very_many = report.plot_data[plot_very_many.anchor]
    trace_params_very_many = plot_data_very_many["datasets"][0]["trace_params"]
    assert trace_params_very_many["boxpoints"] is False


############################################
# Plot special cases.


def test_bar_plot_no_matching_cats():
    """
    None of the cats are matching thd data, so shouldn't produce a plot
    """
    plot_id = "test_bar_plot_no_matching_cats"

    plot = bargraph.plot(
        {"Sample1": {"Cat0": 1, "Cat1": 1}},
        ["Cat2", "Cat3"],
        {"id": plot_id, "title": "Test: Bar Graph"},
    )
    # Will return a warning message html instead of a plot:
    assert plot is None


def test_bar_plot_all_zero_cats():
    """
    All categories are zero for all samples. With hide_zero_cats=True (default),
    all categories get filtered, so the plot should return None gracefully
    instead of raising ValueError. Regression test for #3481.
    """
    plot = bargraph.plot(
        {"Sample1": {"Cat1": 0, "Cat2": 0}, "Sample2": {"Cat1": 0, "Cat2": 0}},
        ["Cat1", "Cat2"],
        {"id": "test_bar_plot_all_zero_cats", "title": "Test: Bar Graph"},
    )
    assert plot is None


def test_bar_plot_nan_and_inf_values():
    """
    Explicit NaN and infinity values should pass through instead of crashing
    on the whole-number float check. NaN stays NaN, a sample with only NaN
    values is dropped, and normal values are unchanged. Regression test
    for #3852.
    """
    inputs = bargraph.BarPlotInputData.create(
        {
            "Sample1": {"Cat1": float("nan"), "Cat2": 2.0, "Cat3": 2.5},
            "Sample2": {"Cat1": float("inf"), "Cat2": float("-inf"), "Cat3": 1},
            "Sample3": {"Cat1": float("nan"), "Cat2": float("nan"), "Cat3": float("nan")},
        },
        pconfig={"id": "test_bar_plot_nan_and_inf_values", "title": "Test: Bar Graph"},
    )
    dataset = inputs.data[0]
    assert SampleName("Sample3") not in dataset
    sample1 = dataset[SampleName("Sample1")]
    sample2 = dataset[SampleName("Sample2")]
    assert math.isnan(sample1[bargraph.CatName("Cat1")])
    assert sample1[bargraph.CatName("Cat2")] == 2
    assert isinstance(sample1[bargraph.CatName("Cat2")], int)
    assert sample1[bargraph.CatName("Cat3")] == 2.5
    assert sample2[bargraph.CatName("Cat1")] == float("inf")
    assert sample2[bargraph.CatName("Cat2")] == float("-inf")
    assert sample2[bargraph.CatName("Cat3")] == 1


def test_bar_plot_cats_dicts():
    """
    Advanced cats spec - dict with cat properties instead of a simple list
    """
    plot = _verify_rendered(
        bargraph.plot(
            {"Sample1": {"Cat1": 1}},
            {"Cat1": {"name": "My category"}},
            {"id": "test_bar_plot_cats_dicts", "title": "Test: Bar Graph"},
        )
    )
    assert report.plot_data[plot.anchor]["datasets"][0]["cats"][0]["name"] == "My category"


def test_bar_plot_cats_dicts_with_typo():
    """
    A typo in the cat properties dict - will fill in the name from the dict key
    """
    plot = _verify_rendered(
        bargraph.plot(
            {"Sample1": {"Cat1": 2}},
            {"Cat1": {"name_with_typo": "My category"}},
            {"id": "test_bar_plot_cats_dicts_with_typo", "title": "Test: Bar Graph"},
        )
    )

    assert report.plot_data[plot.anchor]["datasets"][0]["cats"][0]["name"] == "Cat1"


def test_bar_plot_cats_mismatch_cats_and_ds_count():
    """
    Multiple datasets, but the list lengths are not matching between data and cats. Should throw an error
    """
    with pytest.raises(RunError):
        bargraph.plot(
            [{"Sample1": {"Cat1": 2}}],
            [{"Cat1": {"name": "My category"}}, {"Cat1": {"name": "My category"}}],
            {"id": "test_bar_plot_cats_mismatch_cats_and_ds_count", "title": "Test: Bar Graph"},
        )


def test_bar_plot_fill_cats():
    """
    Multiple datasets, but only one dict of cats - in this case, should copy these cats between datasets
    """
    plot = _verify_rendered(
        bargraph.plot(
            data=[{"Sample1": {"Cat1": 2, "Cat2": 2}}, {"Sample1": {"Cat1": 2, "Cat3": 2}}],
            cats={"Cat1": {"name": "My category"}},
            pconfig={"id": "test_bar_plot_fill_cats", "title": "Test: Bar Graph"},
        )
    )
    assert len(report.plot_data[plot.anchor]["datasets"]) == 2
    assert len(report.plot_data[plot.anchor]["datasets"][0]["cats"]) == 1
    assert len(report.plot_data[plot.anchor]["datasets"][1]["cats"]) == 1
    assert report.plot_data[plot.anchor]["datasets"][0]["cats"][0]["name"] == "My category"
    assert report.plot_data[plot.anchor]["datasets"][1]["cats"][0]["name"] == "My category"


def test_bar_plot_no_cats():
    """
    Cats parameter is missing, will fill in one from the data
    """

    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1": {"Cat1": 2, "Cat2": 2},
                "Sample2": {"Cat1": 1, "Cat3": 1},
            },
            pconfig={"id": "test_bar_plot_no_cats", "title": "Test: Bar Graph"},
        )
    )

    assert len(report.plot_data[plot.anchor]["datasets"][0]["cats"]) == 3


def test_bar_plot_sample_groups():
    """
    Test sample_groups configuration for visual grouping
    """
    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1": {"Cat1": 10, "Cat2": 20},
                "Sample2": {"Cat1": 15, "Cat2": 25},
                "Sample3": {"Cat1": 12, "Cat2": 22},
                "Sample4": {"Cat1": 18, "Cat2": 28},
            },
            ["Cat1", "Cat2"],
            {
                "id": "test_bar_plot_sample_groups",
                "title": "Test: Bar Graph with Sample Groups",
                "sample_groups": {
                    "Group 1": [["Sample1", "Sample1"], ["Sample2", "Sample2"]],
                    "Group 2": [["Sample3", "Sample3"], ["Sample4", "Sample4"]],
                },
            },
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    # Samples should be reordered according to groups
    assert ds["samples"] == ["Sample4", "Sample3", "Sample2", "Sample1"]  # reversed for display
    # Group labels should be present
    assert ds["group_labels"] == ["Group 2", "Group 2", "Group 1", "Group 1"]  # reversed


def test_bar_plot_sample_groups_with_names():
    """
    Test sample_groups with custom group names (now directly in dict keys)
    """
    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1": {"Cat1": 10},
                "Sample2": {"Cat1": 15},
            },
            ["Cat1"],
            {
                "id": "test_bar_plot_sample_groups_with_names",
                "title": "Test: Bar Graph with Named Groups",
                "sample_groups": {
                    "Condition A": [["Sample1", "Sample1"]],
                    "Condition B": [["Sample2", "Sample2"]],
                },
            },
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    # Custom group names should be used
    assert ds["group_labels"] == ["Condition B", "Condition A"]  # reversed


def test_bar_plot_sample_groups_ungrouped():
    """
    Test that samples not in any group get added to 'Other'
    """
    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1": {"Cat1": 10},
                "Sample2": {"Cat1": 15},
                "Sample3": {"Cat1": 20},
            },
            ["Cat1"],
            {
                "id": "test_bar_plot_sample_groups_ungrouped",
                "title": "Test: Bar Graph with Ungrouped Samples",
                "sample_groups": {"Group 1": [["Sample1", "Sample1"]]},  # Sample2 and Sample3 not in any group
            },
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    # Sample1 should be in Group 1, others in Other
    # Order: grouped samples first (Sample1), then ungrouped (Sample2, Sample3)
    assert "Other" in ds["group_labels"]
    assert "Group 1" in ds["group_labels"]


def test_bar_plot_sample_groups_disables_sort():
    """
    Test that sample_groups disables sort_samples
    """
    inputs = bargraph.BarPlotInputData.create(
        {"Sample1": {"Cat1": 10}, "Sample2": {"Cat1": 15}},
        ["Cat1"],
        {
            "id": "test_bar_plot_sample_groups_disables_sort",
            "title": "Test",
            "sample_groups": {"Group 1": [["Sample1", "Sample1"]], "Group 2": [["Sample2", "Sample2"]]},
            "sort_samples": True,  # Should be overridden
        },
    )

    assert inputs.pconfig.sort_samples is False


def test_bar_plot_sample_groups_disables_clustering():
    """
    Test that sample_groups disables cluster_samples
    """
    inputs = bargraph.BarPlotInputData.create(
        {"Sample1": {"Cat1": 10}, "Sample2": {"Cat1": 15}},
        ["Cat1"],
        {
            "id": "test_bar_plot_sample_groups_disables_clustering",
            "title": "Test",
            "sample_groups": {"Group 1": [["Sample1", "Sample1"]], "Group 2": [["Sample2", "Sample2"]]},
            "cluster_samples": True,  # Should be overridden
        },
    )

    assert inputs.pconfig.cluster_samples is False


def test_bar_plot_sample_groups_empty_group():
    """
    Test that empty groups (groups with no matching samples) are handled gracefully
    """
    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1": {"Cat1": 10},
                "Sample2": {"Cat1": 15},
            },
            ["Cat1"],
            {
                "id": "test_bar_plot_sample_groups_empty_group",
                "title": "Test: Bar Graph with Empty Group",
                "sample_groups": {
                    "Group A": [["Sample1", "Sample1"]],
                    "Empty Group": [["NonExistentSample", "NonExistent"]],  # This group has no matching samples
                    "Group B": [["Sample2", "Sample2"]],
                },
            },
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    # Only samples that exist should be in the output
    # Empty group should not contribute any samples or labels
    assert len(ds["samples"]) == 2
    assert len(ds["group_labels"]) == 2
    # Group labels should be "Group A" and "Group B" (no "Empty Group")
    assert "Empty Group" not in ds["group_labels"]


def test_bar_plot_sample_groups_multiple_entries():
    """
    Test same sample appearing in multiple groups with lists for offset alignment
    """
    plot = _verify_rendered(
        bargraph.plot(
            {
                "Sample1_25nt": {"Frame0": 50, "Frame1": 30, "Frame2": 20},
                "Sample1_26nt": {"Frame0": 60, "Frame1": 25, "Frame2": 15},
                "Sample2_25nt": {"Frame0": 55, "Frame1": 28, "Frame2": 17},
                "Sample2_26nt": {"Frame0": 65, "Frame1": 22, "Frame2": 13},
            },
            ["Frame0", "Frame1", "Frame2"],
            {
                "id": "test_bar_plot_sample_groups_multiple_entries",
                "title": "Test: Bar Graph with Multiple Entries Per Sample",
                "sample_groups": {
                    "25nt": [["Sample1_25nt", "Sample1"], ["Sample2_25nt", "Sample2"]],
                    "26nt": [["Sample1_26nt", "Sample1"], ["Sample2_26nt", "Sample2"]],
                },
            },
        )
    )

    ds = report.plot_data[plot.anchor]["datasets"][0]
    # All 4 samples should be present
    assert len(ds["samples"]) == 4
    # Group labels should have 2 of each type
    assert ds["group_labels"].count("25nt") == 2
    assert ds["group_labels"].count("26nt") == 2
    # Offset groups should map sample keys to their base sample names
    assert ds["offset_groups"]["Sample1_25nt"] == "Sample1"
    assert ds["offset_groups"]["Sample1_26nt"] == "Sample1"
    assert ds["offset_groups"]["Sample2_25nt"] == "Sample2"
    assert ds["offset_groups"]["Sample2_26nt"] == "Sample2"


def test_linegraph_axis_controlled_by_switches_valid():
    """Test that valid axis_controlled_by_switches values are accepted."""
    # Test with yaxis only (default behavior)
    config1 = LinePlotConfig(id="test1", title="Test", axis_controlled_by_switches=["yaxis"])
    assert config1.axis_controlled_by_switches == ["yaxis"]

    # Test with xaxis only
    config2 = LinePlotConfig(id="test2", title="Test", axis_controlled_by_switches=["xaxis"])
    assert config2.axis_controlled_by_switches == ["xaxis"]

    # Test with both axes
    config3 = LinePlotConfig(id="test3", title="Test", axis_controlled_by_switches=["xaxis", "yaxis"])
    assert config3.axis_controlled_by_switches == ["xaxis", "yaxis"]

    # Test with None (default)
    config4 = LinePlotConfig(id="test4", title="Test")
    assert config4.axis_controlled_by_switches is None


def test_linegraph_axis_controlled_by_switches_invalid():
    """Test that invalid axis_controlled_by_switches values are rejected with a useful error."""
    with patch("logging.Logger.error") as err:
        config = LinePlotConfig(id="test", title="Test", axis_controlled_by_switches=["invalid"])
        assert config.axis_controlled_by_switches is None
        errs = "\n".join(call.args[0] for call in err.mock_calls if call.args)
        assert "'axis_controlled_by_switches'" in errs
        assert "Literal['xaxis', 'yaxis']" in errs


def test_linegraph_axis_controlled_by_switches_string_instead_of_list():
    """Test that a flat string instead of a list is rejected with a useful error."""
    with patch("logging.Logger.error") as err:
        config = LinePlotConfig(id="test", title="Test", axis_controlled_by_switches="yaxis")  # type: ignore
        assert config.axis_controlled_by_switches is None
        errs = "\n".join(call.args[0] for call in err.mock_calls if call.args)
        assert "'axis_controlled_by_switches'" in errs
        assert "expected type 'list[Literal['xaxis', 'yaxis']]'" in errs


def test_linegraph_axis_controlled_by_switches_in_plot():
    """Test that axis_controlled_by_switches works in actual plot creation."""
    dataset = {"Sample1": {0: 1, 1: 2}}

    # Test with xaxis
    plot = _verify_rendered(
        linegraph.plot(
            dataset,
            LinePlotConfig(id="test_axis_xaxis", title="Test", axis_controlled_by_switches=["xaxis"]),
        )
    )
    assert isinstance(plot, linegraph.LinePlot)


def test_linegraph_smooth():
    SMOOTH_TO = 2
    dataset = {"Smoothed": {0: 1, 1: 1, 2: 1}, "Unsmoothed": {0: 1, 1: 1}}

    plot = _verify_rendered(
        linegraph.plot(
            dataset,
            {"id": "test_linegraph_smooth", "title": "Test: Line Graph", "smooth_points": SMOOTH_TO},
        )
    )

    for in_series, out_series in zip(dataset.values(), report.plot_data[plot.anchor]["datasets"][0]["lines"]):
        assert min(len(in_series), SMOOTH_TO) == len(out_series["pairs"])


def test_linegraph_multiple_datasets():
    plot = _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 1}}, {"Sample1": {0: 2, 1: 2}}],
            {
                "id": "test_linegraph_multiple_datasets",
                "title": "Test: Line Graph",
                "data_labels": ["Dataset1", "Dataset2"],
            },
        )
    )

    assert len(report.plot_data[plot.anchor]["datasets"]) == 2


def test_missing_pconfig(reset):
    from multiqc import config

    config.strict = True

    linegraph.plot({"Sample1": {0: 1, 1: 1}})
    assert report.lint_errors == [
        "pconfig with required fields 'id' and 'title' must be provided for plot LinePlotConfig",
    ]

    _verify_rendered(linegraph.plot({"Sample1": {0: 1, 1: 1}}))
    plot_id = next(iter(report.plot_data.keys()))
    assert plot_id.startswith("lineplot-")


@pytest.mark.parametrize("strict", [True, False])
def test_incorrect_fields(strict, reset):
    from multiqc import config

    config.strict = strict

    pconfig = {
        "id": "test_incorrect_fields",
        "title": "Test: Line Graph",
        "unknown_field": "value",
        "x_lines": "wrong_type",
    }

    if strict:
        with pytest.raises(ModuleConfigValidationError):
            linegraph.plot({"Sample1": {0: 1, 1: 1}}, pconfig=pconfig)
    else:
        with patch("logging.Logger.error") as err, patch("logging.Logger.warning") as warn:
            _verify_rendered(linegraph.plot({"Sample1": {0: 1, 1: 1}}, pconfig=pconfig))
            errs = "\n".join(call.args[0] for call in err.mock_calls if call.args)
            assert "• 'x_lines': failed to parse value 'wrong_type'" in errs
            assert "errors while parsing lineplot.pconfig[id='test_incorrect_fields']" in errs
            warnings = "\n".join(call.args[0] for call in warn.mock_calls if call.args)
            assert "• 'unknown_field': unrecognized field" in warnings
        assert "test_incorrect_fields" in report.plot_data


@pytest.mark.parametrize("strict", [True, False])
def test_missing_id_and_title(strict, reset):
    from multiqc import config

    config.strict = strict
    if strict:
        with pytest.raises(ModuleConfigValidationError):
            linegraph.plot({"Sample1": {0: 1, 1: 1}}, pconfig={})
    else:
        with patch("logging.Logger.error") as log:
            _verify_rendered(linegraph.plot({"Sample1": {0: 1, 1: 1}}, pconfig={}))
            errs = "\n".join(call.args[0] for call in log.mock_calls if call.args)
            assert "• 'id': missing required field" in errs
            assert "• 'title': missing required field" in errs
        plot_id = next(iter(report.plot_data.keys()))
        assert plot_id.startswith("lineplot-")


def test_incorrect_color():
    with patch("logging.Logger.error") as err:
        _verify_rendered(
            linegraph.plot(
                {"Sample1": {0: 1, 1: 1}},
                pconfig={
                    "id": "test_incorrect_color",
                    "title": "Line Graph",
                    "extra_series": [{"color": "invalid"}],
                },
            )
        )
        errs = "\n".join(call.args[0] for call in err.mock_calls if call.args)
        assert "• 'color': invalid color value 'invalid'" in errs


def test_extra_series_multiple_datasets():
    """Should zip series with the datasets"""
    plot_id = "my_plot"
    _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 1}}, {"Sample1": {0: 2, 1: 2}}],
            pconfig=LinePlotConfig(
                id=plot_id,
                title="Line Graph",
                extra_series=[Series(pairs=[(1, 2)], name="Extra1")],
            ),
        )
    )

    anchor = Anchor(plot_id)
    assert len(report.plot_data[anchor]["datasets"][0]["lines"]) == 2
    assert len(report.plot_data[anchor]["datasets"][0]["lines"][0]["pairs"]) == 2
    assert len(report.plot_data[anchor]["datasets"][0]["lines"][1]["pairs"]) == 1
    assert report.plot_data[anchor]["datasets"][0]["lines"][0]["name"] == "Sample1"
    assert report.plot_data[anchor]["datasets"][0]["lines"][1]["name"] == "Extra1"

    assert len(report.plot_data[anchor]["datasets"][1]["lines"]) == 2
    assert len(report.plot_data[anchor]["datasets"][1]["lines"][0]["pairs"]) == 2
    assert len(report.plot_data[anchor]["datasets"][1]["lines"][1]["pairs"]) == 1
    assert report.plot_data[anchor]["datasets"][1]["lines"][0]["name"] == "Sample1"
    assert report.plot_data[anchor]["datasets"][1]["lines"][1]["name"] == "Extra1"


def test_multiple_extra_series():
    """Should add two series to the dataset in addition to the main data"""
    plot_id = "my_plot"
    _verify_rendered(
        linegraph.plot(
            {"Sample1": {0: 1, 1: 1}},
            pconfig=LinePlotConfig(
                id=plot_id,
                title="Line Graph",
                extra_series=[Series(pairs=[(1, 2)], name="Extra1"), Series(pairs=[(2, 3)], name="Extra2")],
            ),
        )
    )

    anchor = Anchor(plot_id)
    assert len(report.plot_data[anchor]["datasets"]) == 1
    assert len(report.plot_data[anchor]["datasets"][0]["lines"]) == 3
    assert len(report.plot_data[anchor]["datasets"][0]["lines"][0]["pairs"]) == 2
    assert len(report.plot_data[anchor]["datasets"][0]["lines"][1]["pairs"]) == 1
    assert len(report.plot_data[anchor]["datasets"][0]["lines"][2]["pairs"]) == 1
    assert report.plot_data[anchor]["datasets"][0]["lines"][0]["name"] == "Sample1"
    assert report.plot_data[anchor]["datasets"][0]["lines"][1]["name"] == "Extra1"
    assert report.plot_data[anchor]["datasets"][0]["lines"][2]["name"] == "Extra2"


def test_extra_series_multiple_datasets_different_series():
    """Should zip series with the datasets"""
    plot_id = "my_plot"
    datasets = [{"Sample1": {0: 1, 1: 1}}, {"Sample1": {0: 2, 1: 2}}]
    _verify_rendered(
        linegraph.plot(
            datasets,
            pconfig=LinePlotConfig(
                id=plot_id,
                title="Line Graph",
                extra_series=[[Series(pairs=[(1, 2)], name="Extra1")], [Series(pairs=[(2, 3)], name="Extra2")]],
            ),
        )
    )

    anchor = Anchor(plot_id)
    assert len(report.plot_data[anchor]["datasets"]) == 2
    for ds in report.plot_data[anchor]["datasets"]:
        assert len(ds["lines"]) == 2
        assert len(ds["lines"][0]["pairs"]) == 2
        assert len(ds["lines"][1]["pairs"]) == 1
        assert ds["lines"][0]["name"] == "Sample1"
    assert report.plot_data[anchor]["datasets"][0]["lines"][1]["name"] == "Extra1"
    assert report.plot_data[anchor]["datasets"][1]["lines"][1]["name"] == "Extra2"


def test_extra_series_multiple_datasets_multiple_series():
    """Should copy the extra series to all datasets"""
    plot_id = "my_plot"
    _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 1}}, {"Sample1": {0: 2, 1: 2}}],
            pconfig=LinePlotConfig(
                id=plot_id,
                title="Line Graph",
                extra_series=[Series(pairs=[(1, 2)], name="Extra1"), Series(pairs=[(2, 3)], name="Extra2")],
            ),
        )
    )

    anchor = Anchor(plot_id)
    assert len(report.plot_data[anchor]["datasets"]) == 2
    for ds in report.plot_data[anchor]["datasets"]:
        assert len(ds["lines"]) == 3
        assert len(ds["lines"][0]["pairs"]) == 2
        assert len(ds["lines"][1]["pairs"]) == 1
        assert len(ds["lines"][2]["pairs"]) == 1
        assert ds["lines"][0]["name"] == "Sample1"
        assert ds["lines"][1]["name"] == "Extra1"
        assert ds["lines"][2]["name"] == "Extra2"


def test_dash_styles():
    plot_id = "my_plot"
    pconfig = {
        "id": plot_id,
        "title": "Line Graph",
        "extra_series": [
            {"dash": "dash", "pairs": [(1, 1)]},
            {"dashStyle": "dash", "pairs": [(1, 1)]},
            {"dash": "ShortDash", "pairs": [(1, 1)]},
            {"dashStyle": "ShortDash", "pairs": [(1, 1)]},
        ],
    }
    data = {
        "Sample1": {0: 1, 1: 1},
    }
    anchor = Anchor(plot_id)
    with patch("logging.Logger.warning") as log:
        _verify_rendered(linegraph.plot(data, pconfig=pconfig))
        warnings = "\n".join(call.args[0] for call in log.mock_calls if call.args)
        assert "• 'extra_series': 'dashStyle' field is deprecated. Please use 'dash' instead" in warnings
        assert "• 'dash': 'ShortDash' is a deprecated dash style, use 'dash'" in warnings
    assert len(report.plot_data[anchor]["datasets"][0]["lines"]) == 5
    for line in report.plot_data[anchor]["datasets"][0]["lines"][1:]:
        assert line["dash"] == "dash"


def test_table_default_sort():
    from multiqc.plots.table_object import _get_sortlist_js

    headers: dict[str, ColumnDict] = {"x": {"title": "Metric X"}, "y": {"title": "Metric Y"}}
    p = table.plot(
        data={
            "sample1": {"x": 1, "y": 2},
            "sample2": {"x": 3, "y": 4},
        },
        headers=headers,
        pconfig=table.TableConfig(
            id="table",
            title="Table",
            defaultsort=[
                {"column": "y", "direction": "desc"},
                {"column": "x", "direction": "asc"},
            ],
        ),
    )
    assert isinstance(p, Plot)
    sort_string = _get_sortlist_js(p.datasets[0].dt)
    assert sort_string == "[[2, 1], [1, 0]]"


def test_disabled_table_column():
    config.custom_table_header_config = {"general_stats_table": {"first-score": {"enabled": False}}}
    first_score: ColumnDict = {"namespace": "First"}
    plot = table.plot_with_sections(
        data={
            SectionKey("first"): {"sample": {"score": 97, "count": 8}, "only_disabled": {"score": 2}},
            SectionKey("second"): {"sample": {"score": 5}},
        },
        headers={
            SectionKey("first"): {
                ColumnKey("score"): first_score,
                ColumnKey("count"): {"hidden": True},
            },
            SectionKey("second"): {ColumnKey("score"): {"namespace": "Second"}},
        },
        pconfig=table.TableConfig(id="general_stats_table", title="Stats", save_file=True, raw_data_fn="stats"),
    )
    assert isinstance(plot, Plot)
    dataset = plot.datasets[0]
    assert "enabled" not in first_score  # Other tables can reuse the header
    assert set(dataset.header_by_metric) == {"count", "second-score"}
    with patch.object(report, "write_data_file") as write:
        html, modal = render_html(dataset.dt, plot.anchor, Anchor("test"), Anchor("test"))
    assert [td.text for td in BeautifulSoup(html, "html.parser").select("tbody td")] == ["8", "5"]
    controls = BeautifulSoup(modal, "html.parser").select("input.mqc_table_col_visible")
    assert [c["value"] for c in controls] == ["count", "second-score"]
    assert not controls[0].has_attr("checked")
    write.assert_any_call({"sample": {"count": 8, "second-score": 5}}, "stats")


def test_table_custom_plot_config_hidden(reset):
    """
    Test that custom_plot_config can set column properties at the table level.
    When 'hidden: true' is set at the table level, all columns should be hidden.
    """
    table_id = "test_table_hidden"

    # Set custom_plot_config for this table
    config.custom_plot_config = {
        table_id: {
            "hidden": True,  # Should apply to all columns
        }
    }

    headers: dict[str, ColumnDict] = {
        "x": {"title": "Metric X"},
        "y": {"title": "Metric Y"},
        "z": {"title": "Metric Z"},
    }

    p = table.plot(
        data={
            "sample1": {"x": 1, "y": 2, "z": 3},
            "sample2": {"x": 4, "y": 5, "z": 6},
        },
        headers=headers,
        pconfig=table.TableConfig(id=table_id, title="Test Table"),
    )

    assert isinstance(p, Plot)

    # Check that all columns are hidden
    dt = p.datasets[0].dt
    for section in dt.section_by_id.values():
        for col_key, col_meta in section.column_by_key.items():
            assert col_meta.hidden is True, f"Column {col_key} should be hidden"


def test_table_custom_plot_config_scale(reset):
    """
    Test that custom_plot_config can set the color scale at the table level.
    When 'scale: RdYlGn' is set at the table level, all columns should use that scale.
    """
    table_id = "test_table_scale"

    # Set custom_plot_config for this table
    config.custom_plot_config = {
        table_id: {
            "scale": "RdYlGn",  # Should apply to all columns
        }
    }

    headers: dict[str, ColumnDict] = {
        "x": {"title": "Metric X", "scale": "Blues"},  # This should be overridden
        "y": {"title": "Metric Y", "scale": "Reds"},  # This should be overridden
        "z": {"title": "Metric Z"},  # This should get RdYlGn
    }

    p = table.plot(
        data={
            "sample1": {"x": 1, "y": 2, "z": 3},
            "sample2": {"x": 4, "y": 5, "z": 6},
        },
        headers=headers,
        pconfig=table.TableConfig(id=table_id, title="Test Table"),
    )

    assert isinstance(p, Plot)

    # Check that all columns have the RdYlGn scale
    dt = p.datasets[0].dt
    for section in dt.section_by_id.values():
        for col_key, col_meta in section.column_by_key.items():
            assert col_meta.scale == "RdYlGn", f"Column {col_key} should have scale 'RdYlGn', got '{col_meta.scale}'"


def test_table_custom_plot_config_multiple_properties(reset):
    """
    Test that custom_plot_config can set multiple column properties at once.
    """
    table_id = "test_table_multi"

    # Set multiple properties at the table level
    config.custom_plot_config = {
        table_id: {
            "hidden": False,
            "scale": "Purples",
            "suffix": " units",
        }
    }

    headers: dict[str, ColumnDict] = {
        "x": {"title": "Metric X", "hidden": True},  # Should be overridden to False
        "y": {"title": "Metric Y"},
    }

    p = table.plot(
        data={
            "sample1": {"x": 1, "y": 2},
            "sample2": {"x": 3, "y": 4},
        },
        headers=headers,
        pconfig=table.TableConfig(id=table_id, title="Test Table"),
    )

    assert isinstance(p, Plot)

    # Check that all properties are applied
    dt = p.datasets[0].dt
    for section in dt.section_by_id.values():
        for col_key, col_meta in section.column_by_key.items():
            assert col_meta.hidden is False, f"Column {col_key} should not be hidden"
            assert col_meta.scale == "Purples", f"Column {col_key} should have scale 'Purples'"
            assert col_meta.suffix == " units", f"Column {col_key} should have suffix ' units'"


def test_table_custom_plot_config_invalid_field(reset):
    """
    Test that invalid fields in custom_plot_config are silently ignored.
    This should not crash when a table-level property doesn't exist on TableConfig.
    """
    table_id = "test_table_invalid"

    # Set invalid properties - 'hidden' is not a TableConfig field, only a ColumnMeta field
    config.custom_plot_config = {
        table_id: {
            "hidden": True,  # Valid ColumnMeta field, should apply to columns
            "invalid_field": "value",  # Invalid field, should be ignored
        }
    }

    headers: dict[str, ColumnDict] = {
        "x": {"title": "Metric X"},
        "y": {"title": "Metric Y"},
    }

    # This should not raise an error
    p = table.plot(
        data={
            "sample1": {"x": 1, "y": 2},
            "sample2": {"x": 3, "y": 4},
        },
        headers=headers,
        pconfig=table.TableConfig(id=table_id, title="Test Table"),
    )

    assert isinstance(p, Plot)

    # Check that the valid field (hidden) was applied
    dt = p.datasets[0].dt
    for section in dt.section_by_id.values():
        for col_key, col_meta in section.column_by_key.items():
            assert col_meta.hidden is True, f"Column {col_key} should be hidden"


def test_linegraph_custom_plot_config_y_bands(reset):
    """
    Test that custom_plot_config can set y_bands as dictionaries that get properly
    converted to LineBand objects.

    This is a regression test for https://github.com/MultiQC/MultiQC/issues/3457
    where y_bands specified via custom_plot_config were not being parsed into
    LineBand objects because setattr bypassed the validation.
    """
    from multiqc.plots.plot import LineBand

    plot_id = "test_linegraph_y_bands"

    # Set custom_plot_config with y_bands as raw dictionaries
    config.custom_plot_config = {
        plot_id: {
            "y_bands": [
                {"from": 0, "to": 40, "color": "#e6c3c3"},
                {"from": 40, "to": 80, "color": "#e6dcc3"},
                {"from": 80, "to": 100, "color": "#c3e6c3"},
            ]
        }
    }

    plot = _verify_rendered(
        linegraph.plot(
            {"Sample1": {0: 50, 1: 60, 2: 70}},
            linegraph.LinePlotConfig(id=plot_id, title="Test: Line Graph with Y Bands"),
        )
    )

    # Verify that y_bands are properly converted to LineBand objects
    assert plot.pconfig.y_bands is not None
    assert len(plot.pconfig.y_bands) == 3
    for band in plot.pconfig.y_bands:
        assert isinstance(band, LineBand), f"Expected LineBand, got {type(band)}"

    # Verify specific band values
    assert plot.pconfig.y_bands[0].from_ == 0
    assert plot.pconfig.y_bands[0].to == 40
    assert plot.pconfig.y_bands[0].color == "#e6c3c3"

    # Shapes are per-dataset (see Plot._set_y_bands_and_range). For a single-dataset
    # plot, that's just datasets[0].
    shapes = plot.datasets[0].layout.get("shapes", [])
    y_band_shapes = [s for s in shapes if s["type"] == "rect" and s["xref"] == "paper"]
    assert len(y_band_shapes) == 3
    band_y_values = sorted({(s["y0"], s["y1"]) for s in y_band_shapes})
    assert (0, 40) in band_y_values
    assert (40, 80) in band_y_values
    assert (80, 100) in band_y_values


def test_linegraph_custom_plot_config_x_lines(reset):
    """
    Test that custom_plot_config can set x_lines as dictionaries that get properly
    converted to FlatLine objects.
    """
    from multiqc.plots.plot import FlatLine

    plot_id = "test_linegraph_x_lines"

    # Set custom_plot_config with x_lines as raw dictionaries
    config.custom_plot_config = {
        plot_id: {
            "x_lines": [
                {"value": 50, "color": "#ff0000", "width": 2},
            ]
        }
    }

    plot = _verify_rendered(
        linegraph.plot(
            {"Sample1": {0: 10, 50: 60, 100: 70}},
            linegraph.LinePlotConfig(id=plot_id, title="Test: Line Graph with X Lines"),
        )
    )

    # Verify that x_lines are properly converted to FlatLine objects
    assert plot.pconfig.x_lines is not None
    assert len(plot.pconfig.x_lines) == 1
    assert isinstance(plot.pconfig.x_lines[0], FlatLine)
    assert plot.pconfig.x_lines[0].value == 50
    assert plot.pconfig.x_lines[0].color == "#ff0000"


def test_linegraph_custom_plot_config_deprecated_y_plot_bands(reset):
    """
    Test that the deprecated camelCase alias yPlotBands is still parsed correctly
    when set via custom_plot_config — the docs example used to use this form, so
    users on existing configs should not see pydantic serializer warnings.

    Regression test for the deprecated-alias path in the fix for
    https://github.com/MultiQC/MultiQC/issues/3457.
    """
    from multiqc.plots.plot import LineBand

    plot_id = "test_linegraph_y_plot_bands_deprecated"

    config.custom_plot_config = {
        plot_id: {
            "yPlotBands": [
                {"from": 0, "to": 40, "color": "#e6c3c3"},
                {"from": 40, "to": 80, "color": "#e6dcc3"},
            ]
        }
    }

    plot = _verify_rendered(
        linegraph.plot(
            {"Sample1": {0: 50, 1: 60, 2: 70}},
            linegraph.LinePlotConfig(id=plot_id, title="Test: deprecated yPlotBands"),
        )
    )

    # Deprecated alias should be redirected to the modern y_bands field and parsed
    # into LineBand objects (not raw dicts).
    assert plot.pconfig.y_bands is not None
    assert len(plot.pconfig.y_bands) == 2
    for band in plot.pconfig.y_bands:
        assert isinstance(band, LineBand), f"Expected LineBand, got {type(band)}"
    assert plot.pconfig.y_bands[0].from_ == 0
    assert plot.pconfig.y_bands[0].to == 40
    assert plot.pconfig.y_bands[0].color == "#e6c3c3"


def test_linegraph_custom_plot_config_per_tab_y_bands(reset):
    """
    Test that custom_plot_config can target a single tab in a multi-data_labels
    plot via the nested `data_labels:` dict form, keyed by tab name.

    Regression test for the OP of https://github.com/MultiQC/MultiQC/issues/3457:
    user wants y_bands on just one of multiple subplots (e.g. only the "MQ" tab
    in samtools-coverage), not all of them.
    """
    from multiqc.plots.plot import LineBand

    plot_id = "test_linegraph_per_tab_y_bands"

    config.custom_plot_config = {
        plot_id: {
            "data_labels": {
                "Second": {
                    "y_bands": [
                        {"from": 50, "to": 60, "color": "#c3e6c3"},
                    ],
                },
            },
        },
    }

    plot = _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 2}}, {"Sample1": {0: 10, 1: 20}}],
            {
                "id": plot_id,
                "title": "Test: per-tab y_bands",
                "data_labels": [{"name": "First"}, {"name": "Second"}],
            },
        )
    )

    # The override is parsed into LineBand objects and stored on the matching tab.
    second_dl = plot.pconfig.data_labels[1]
    assert isinstance(second_dl, dict)
    assert second_dl["name"] == "Second"
    bands = second_dl.get("y_bands")
    assert bands is not None and len(bands) == 1
    assert isinstance(bands[0], LineBand)
    assert bands[0].from_ == 50
    assert bands[0].to == 60

    # The "First" tab should have no y_bands.
    first_dl = plot.pconfig.data_labels[0]
    assert isinstance(first_dl, dict)
    assert "y_bands" not in first_dl

    # Shapes are emitted onto dataset[1] only, not dataset[0].
    first_rects = [
        s for s in plot.datasets[0].layout.get("shapes", []) if s["type"] == "rect" and s.get("xref") == "paper"
    ]
    second_rects = [
        s for s in plot.datasets[1].layout.get("shapes", []) if s["type"] == "rect" and s.get("xref") == "paper"
    ]
    assert first_rects == []
    assert len(second_rects) == 1
    assert (second_rects[0]["y0"], second_rects[0]["y1"]) == (50, 60)


def test_linegraph_custom_plot_config_per_tab_positional_index(reset):
    """
    Test that integer keys in the per-tab override dict are treated as positional
    indices into data_labels.
    """
    from multiqc.plots.plot import FlatLine

    plot_id = "test_linegraph_per_tab_positional"

    config.custom_plot_config = {
        plot_id: {
            "data_labels": {
                0: {"y_lines": [{"value": 5, "color": "#ff0000"}]},
            },
        },
    }

    plot = _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 2}}, {"Sample1": {0: 10, 1: 20}}],
            {
                "id": plot_id,
                "title": "Test: per-tab positional",
                "data_labels": [{"name": "A"}, {"name": "B"}],
            },
        )
    )

    first_dl = plot.pconfig.data_labels[0]
    assert isinstance(first_dl, dict)
    lines = first_dl.get("y_lines")
    assert lines is not None and len(lines) == 1
    assert isinstance(lines[0], FlatLine)
    assert lines[0].value == 5

    first_lines = [s for s in plot.datasets[0].layout.get("shapes", []) if s["type"] == "line"]
    second_lines = [s for s in plot.datasets[1].layout.get("shapes", []) if s["type"] == "line"]
    assert len(first_lines) == 1
    assert second_lines == []


def test_linegraph_custom_plot_config_per_tab_unmatched_name(reset, caplog):
    """
    Test that an unmatched tab name in the per-tab override is logged as a warning
    and does not affect the plot.
    """
    plot_id = "test_linegraph_per_tab_unmatched"

    config.custom_plot_config = {
        plot_id: {
            "data_labels": {
                "Nonexistent": {"y_bands": [{"from": 0, "to": 10, "color": "#c3e6c3"}]},
            },
        },
    }

    with caplog.at_level("WARNING"):
        plot = _verify_rendered(
            linegraph.plot(
                [{"Sample1": {0: 1, 1: 2}}, {"Sample1": {0: 10, 1: 20}}],
                {
                    "id": plot_id,
                    "title": "Test: per-tab unmatched",
                    "data_labels": [{"name": "A"}, {"name": "B"}],
                },
            )
        )

    assert any("Nonexistent" in rec.message for rec in caplog.records)
    for dl in plot.pconfig.data_labels:
        assert isinstance(dl, dict)
        assert "y_bands" not in dl
    for dataset in plot.datasets:
        rects = [s for s in dataset.layout.get("shapes", []) if s["type"] == "rect"]
        assert rects == []


def test_linegraph_custom_plot_config_per_tab_with_plot_level_bands(reset):
    """
    Plot-level y_bands still apply to every tab; per-tab y_lines layer on top
    of just one tab.
    """
    plot_id = "test_linegraph_per_tab_layered"

    config.custom_plot_config = {
        plot_id: {
            "y_bands": [{"from": 0, "to": 5, "color": "#e6c3c3"}],
            "data_labels": {
                "B": {"y_lines": [{"value": 15, "color": "#0000ff"}]},
            },
        },
    }

    plot = _verify_rendered(
        linegraph.plot(
            [{"Sample1": {0: 1, 1: 2}}, {"Sample1": {0: 10, 1: 20}}],
            {
                "id": plot_id,
                "title": "Test: per-tab layered",
                "data_labels": [{"name": "A"}, {"name": "B"}],
            },
        )
    )

    rect0 = [s for s in plot.datasets[0].layout.get("shapes", []) if s["type"] == "rect"]
    rect1 = [s for s in plot.datasets[1].layout.get("shapes", []) if s["type"] == "rect"]
    assert len(rect0) == 1
    assert len(rect1) == 1
    assert (rect0[0]["y0"], rect0[0]["y1"]) == (0, 5)

    line0 = [s for s in plot.datasets[0].layout.get("shapes", []) if s["type"] == "line"]
    line1 = [s for s in plot.datasets[1].layout.get("shapes", []) if s["type"] == "line"]
    assert line0 == []
    assert len(line1) == 1
    assert line1[0]["y0"] == 15


@pytest.mark.parametrize(
    "ps_lines, expected",
    [
        ([b"root 1 /run/rosetta/rosetta /usr/bin/python3"], True),
        ([b"root 1 /usr/bin/python3"], False),
    ],
)
def test_rosetta_check_with_non_ascii_process(ps_lines, expected):
    """
    Another process with UTF-8 in its command line must not break the check when the locale is ASCII
    """
    ps_output = b"\n".join(ps_lines + ["user 2 echo café – done".encode()])

    def check_output(args, **kwargs):
        if kwargs.get("universal_newlines") or kwargs.get("text"):
            return ps_output.decode("ascii")  # what an ASCII locale does
        return ps_output

    is_running_under_rosetta.cache_clear()
    try:
        with (
            patch("multiqc.plots.plot.platform.machine", return_value="x86_64"),
            patch("multiqc.plots.plot.subprocess.check_output", side_effect=check_output),
        ):
            assert is_running_under_rosetta() is expected
    finally:
        is_running_under_rosetta.cache_clear()


def test_export_processes_start_method():
    expected = multiprocessing.get_context("fork").Process if platform.system() == "Linux" else multiprocessing.Process
    assert ExportProcess.__bases__ == (expected,)
    assert BatchExportProcess.__bases__ == (expected,)
