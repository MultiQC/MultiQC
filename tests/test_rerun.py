import copy
import json
import logging
import math
from datetime import datetime, timedelta, timezone
from typing import Any
from zoneinfo import ZoneInfo

import polars as pl
import pytest

import multiqc
from multiqc import config, report
from multiqc.core import data_export, tmp_dir
from multiqc.core.data_export import RawRecord
from multiqc.core.plot_data_store import flush_to_parquet, save_report_metadata
from multiqc.core.special_case_modules.load_multiqc_data import LoadMultiqcData, create_plot_input_data_only
from multiqc.core.update_config import ClConfig
from multiqc.plots import table_object
from multiqc.plots.bargraph import BarPlotConfig, BarPlotInputData, CatConf, CatName
from multiqc.plots.box import BoxPlotInputData
from multiqc.plots.linegraph import LinePlotConfig, LinePlotNormalizedInputData, Series
from multiqc.plots.plot import NormalizedPlotInputData, PlotType, plot_anchor
from multiqc.plots.scatter import ScatterNormalizedInputData
from multiqc.plots.table_object import InputRow, TableConfig
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import Anchor, ColumnKey, SampleGroup, SampleName, SectionKey


def test_rerun_parquet(data_dir, tmp_path):
    """Test running MultiQC on intermediate output multiqc_data.parquet.
    Run MultiQC on a set of inputs.
    Then run MultiQC on the multiqc_data.parquet from the first run. The reports should be identical.
    It should only work with multiqc_data.parquet is passed explicitly. Otherwise MultiQC output folder should be ignored.
    """
    # Run 1: Normal run on test data
    run_a_dir = tmp_path / "run_a"
    run_a_dir.mkdir()
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",
        data_dir / "modules/adapterremoval/single_end",
        cfg=ClConfig(output_dir=run_a_dir, strict=True),
    )
    software_metadata = dict(report.software_versions_metadata)
    assert software_metadata

    # Get the first report contents
    with open(run_a_dir / "multiqc_data" / "multiqc_data.json") as f:
        report1_data = json.load(f)

    # Run 2: Run on the intermediate data from run1
    run_b_dir = tmp_path / "run_b"
    run_b_dir.mkdir()
    multiqc.run(run_a_dir / "multiqc_data" / "multiqc.parquet", cfg=ClConfig(output_dir=run_b_dir, strict=True))
    assert set(report.current_plot_inputs) == set(report.plot_by_id)
    assert report.software_versions_metadata == software_metadata

    # Compare reports
    with open(run_b_dir / "multiqc_data" / "multiqc_data.json") as f:
        report2_data = json.load(f)

    # Compare only the relevant fields, not the entire report
    # The 'config_analysis_dir_abs' will be different between runs
    for key in ["report_plot_data"]:
        assert key in report1_data, f"Key {key} missing from first report"
        assert key in report2_data, f"Key {key} missing from second report"
        assert report1_data[key] == report2_data[key], f"Value for {key} differs between reports"


def test_rerun_and_combine(data_dir, tmp_path):
    """Test adding new data to report.
    Run MultiQC on a set of inputs.
    Then run MultiQC on the intermediate output multiqc_data.json of that run, plus add new inputs.
    The output should be the same as if MultiQC was run on the combined inputs directly.
    """
    # Run MultiQC on inputs A
    run_a_dir = tmp_path / "run_a"
    multiqc.run(
        data_dir / "modules/fastp/single_end",
        cfg=ClConfig(
            output_dir=run_a_dir,
            strict=True,
        ),
    )

    # Run MultiQC on outputs of A + inputs B
    run_combined_dir = tmp_path / "run_combined"
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",
        run_a_dir / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(output_dir=run_combined_dir, strict=True),
    )

    with open(run_combined_dir / "multiqc_data" / "multiqc_data.json") as f:
        report_combined_data = json.load(f)

    # Run MultiQC on inputs A + B directly
    run_normal_dir = tmp_path / "run_normal"
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",  # "smalltest_S10_R1_001"
        data_dir / "modules/fastp/single_end",  # "SRR5442949_1"
        cfg=ClConfig(output_dir=run_normal_dir, strict=True),
    )

    with open(run_normal_dir / "multiqc_data" / "multiqc_data.json") as f:
        report_normal_data = json.load(f)

    # Write report plot data to separate files for inspection
    combined_plot_data_file = tmp_path / "combined_plot_data.json"
    normal_plot_data_file = tmp_path / "normal_plot_data.json"
    with open(combined_plot_data_file, "w") as f:
        json.dump(report_combined_data["report_plot_data"], f, indent=4)
    with open(normal_plot_data_file, "w") as f:
        json.dump(report_normal_data["report_plot_data"], f, indent=4)
    print(f"\nCombined plot data written to: {combined_plot_data_file}")
    print(f"Normal plot data written to: {normal_plot_data_file}")

    # Compare only the relevant fields, not the entire report
    # The 'config_analysis_dir_abs' will be different between runs
    for key in [
        "report_data_sources",
        "report_plot_data",
    ]:
        assert key in report_combined_data, f"Key {key} missing from combined report"
        assert key in report_normal_data, f"Key {key} missing from direct report"
        assert report_combined_data[key] == report_normal_data[key], f"Value for {key} differs between reports"


@pytest.mark.parametrize("merge", ["merge", "_merge_df"])
def test_merge_linegraph(merge):
    """Test merging two linegraph inputs.
    Create two different datasets with some overlapping samples.
    Merge them and verify that the overlapping sample from the first dataset is replaced
    by the one from the second dataset, and non-overlapping samples are preserved.
    """
    # Create plot config
    plot_id = "test_merge_plot"
    pconfig = LinePlotConfig(id=plot_id, title="Test Merge Plot")
    anchor = plot_anchor(pconfig)

    # Create first input data - two samples: "Sample1" and "Sample2"
    dataset1 = [
        Series(name="Sample1", pairs=[(0, 1), (1, 2), (2, 3)]),
        Series(name="Sample2", pairs=[(0, 2), (1, 3), (2, 4)]),
    ]
    input_data1 = LinePlotNormalizedInputData(
        anchor=anchor,
        plot_type=PlotType.LINE,
        data=[dataset1],
        pconfig=pconfig,
        sample_names=[SampleName("Sample1"), SampleName("Sample2")],
        creation_date=datetime.now() - timedelta(days=1),
    )

    # Create second input data - two samples: "Sample1" (overlapping) and "Sample3" (new)
    dataset2 = [
        Series(name="Sample1", pairs=[(0, 5), (1, 6), (2, 7)]),  # Different data for Sample1
        Series(name="Sample3", pairs=[(0, 3), (1, 4), (2, 5)]),  # New sample
    ]
    input_data2 = LinePlotNormalizedInputData(
        anchor=anchor,
        plot_type=PlotType.LINE,
        data=[dataset2],
        pconfig=pconfig,
        sample_names=[SampleName("Sample1"), SampleName("Sample3")],
        creation_date=datetime.now(),
    )

    # Merge the two inputs
    merged_data = getattr(LinePlotNormalizedInputData, merge)(input_data1, input_data2)

    # Convert to dataframe for verification - this helps validate the core merging logic
    merged_df = merged_data.to_df()

    # Verify the merged data has three unique samples: Sample1 (from dataset2), Sample2, and Sample3
    unique_samples = merged_df.select("sample").unique().to_series()
    assert len(unique_samples) == 3
    assert "Sample1" in unique_samples
    assert "Sample2" in unique_samples
    assert "Sample3" in unique_samples

    # Group by sample and verify data points
    sample1_data = merged_df.filter(pl.col("sample") == "Sample1")
    sample2_data = merged_df.filter(pl.col("sample") == "Sample2")
    sample3_data = merged_df.filter(pl.col("sample") == "Sample3")

    # Sample1 should have the values from dataset2
    assert sample1_data.height == 3  # 3 data points
    sample1_y_vals = sample1_data.select("y_val").sort("y_val").to_series().to_list()
    assert sample1_y_vals == ["5", "6", "7"]  # Values come from dataset2

    # Sample2 should have values from dataset1 (unchanged)
    assert sample2_data.height == 3
    sample2_y_vals = sample2_data.select("y_val").sort("y_val").to_series().to_list()
    assert sample2_y_vals == ["2", "3", "4"]

    # Sample3 should have values from dataset2
    assert sample3_data.height == 3
    sample3_y_vals = sample3_data.select("y_val").sort("y_val").to_series().to_list()
    assert sample3_y_vals == ["3", "4", "5"]


@pytest.mark.parametrize("merge", ["merge", "_merge_df"])
def test_merge_bargraph(merge):
    """Test merging two bar graph inputs.
    Create two different datasets with some overlapping samples and categories.
    Merge them and verify that the overlapping sample/category data from the first dataset
    is replaced by data from the second dataset, and non-overlapping samples are preserved.
    """
    # Create plot config
    plot_id = "test_bargraph_merge"
    pconfig = BarPlotConfig(id=plot_id, title="Test Bar Graph Merge")
    anchor = plot_anchor(pconfig)

    # Create first input data - two samples with two categories each
    dataset1 = {
        "Sample1": {"Cat1": 10, "Cat2": 15},
        "Sample2": {"Cat1": 20, "Cat2": 25},
    }

    cats1 = {
        "Cat1": CatConf(name="Category 1", color="#ff0000"),
        "Cat2": CatConf(name="Category 2", color="#00ff00"),
    }

    input_data1 = BarPlotInputData(
        anchor=anchor,
        plot_type=PlotType.BAR,
        data=[dataset1],  # type: ignore
        cats=[cats1],  # type: ignore
        pconfig=pconfig,
        creation_date=datetime.now() - timedelta(days=1),
    )

    # Create second input data - two samples: "Sample1" (overlapping) and "Sample3" (new)
    # with two categories: "Cat1" (overlapping) and "Cat3" (new)
    dataset2 = {
        "Sample1": {"Cat1": 30, "Cat3": 35},  # Different data for Sample1/Cat1 and new category
        "Sample3": {"Cat1": 40, "Cat3": 45},  # New sample
    }

    cats2 = {
        "Cat1": CatConf(name="Category 1", color="#ff0000"),
        "Cat3": CatConf(name="Category 3", color="#0000ff"),
    }

    input_data2 = BarPlotInputData(
        anchor=anchor,
        plot_type=PlotType.BAR,
        data=[dataset2],  # type: ignore
        cats=[cats2],  # type: ignore
        pconfig=pconfig,
        creation_date=datetime.now(),
    )

    # Merge the two inputs
    merged_data = getattr(BarPlotInputData, merge)(input_data1, input_data2)

    # Convert to dataframe for verification
    merged_df = merged_data.to_df()

    # Verify the merged data has all samples and categories preserved correctly
    unique_samples = merged_df.select("sample").unique().to_series()
    unique_cats = merged_df.select("category").unique().to_series()

    assert len(unique_samples) == 3
    assert "Sample1" in unique_samples
    assert "Sample2" in unique_samples
    assert "Sample3" in unique_samples

    assert len(unique_cats) == 3
    assert "Cat1" in unique_cats
    assert "Cat2" in unique_cats
    assert "Cat3" in unique_cats

    # Group by sample/category and verify data points
    # Sample1/Cat1 should have the value from dataset2
    sample1_cat1 = merged_df.filter((pl.col("sample") == "Sample1") & (pl.col("category") == "Cat1"))
    assert sample1_cat1.height == 1
    assert float(sample1_cat1.select("bar_value").item()) == 30.0  # Updated value from dataset2

    # Sample1/Cat2 should be overridden
    sample1_cat2 = merged_df.filter((pl.col("sample") == "Sample1") & (pl.col("category") == "Cat2"))
    assert sample1_cat2.height == 0

    # Sample1/Cat3 should be from dataset2
    sample1_cat3 = merged_df.filter((pl.col("sample") == "Sample1") & (pl.col("category") == "Cat3"))
    assert sample1_cat3.height == 1
    assert float(sample1_cat3.select("bar_value").item()) == 35.0

    # Sample3/Cat1 should be from dataset2
    sample3_cat1 = merged_df.filter((pl.col("sample") == "Sample3") & (pl.col("category") == "Cat1"))
    assert sample3_cat1.height == 1
    assert float(sample3_cat1.select("bar_value").item()) == 40.0

    # Sample3/Cat3 should be from dataset2
    sample3_cat3 = merged_df.filter((pl.col("sample") == "Sample3") & (pl.col("category") == "Cat3"))
    assert sample3_cat3.height == 1
    assert float(sample3_cat3.select("bar_value").item()) == 45.0


def _make_grouped_violin_data() -> ViolinPlotInputData:
    """
    Build a ViolinPlotInputData with a multi-row group (aggregate + members),
    simulating what table_sample_merge produces.
    """
    pconfig = TableConfig(id="test_grouped", title="Test Grouped Table")
    anchor = plot_anchor(pconfig)
    table_anchor = Anchor(f"{anchor}_table")

    grouped_data: dict = {
        SectionKey("section1"): {
            SampleGroup("SampleA"): [
                InputRow(sample=SampleName("SampleA"), data={"reads": 20000, "quality": 35.0}),
                InputRow(sample=SampleName("SampleA R1"), data={"reads": 10000, "quality": 34.0}),
                InputRow(sample=SampleName("SampleA R2"), data={"reads": 10000, "quality": 36.0}),
            ],
            SampleGroup("SampleB"): [
                InputRow(sample=SampleName("SampleB"), data={"reads": 15000}),
            ],
        }
    }
    headers: dict = {
        SectionKey("section1"): {
            ColumnKey("reads"): {"title": "Total Reads"},
            ColumnKey("quality"): {"title": "Quality"},
        }
    }

    dt = table_object.DataTable.create(
        data=grouped_data,
        table_id=pconfig.id,
        table_anchor=table_anchor,
        pconfig=pconfig.model_copy(),
        headers=headers,
    )

    return ViolinPlotInputData(
        dt=dt,
        plot_type=PlotType.VIOLIN,
        pconfig=pconfig,
        anchor=anchor,
        show_table_by_default=True,
        creation_date=datetime.now(),
    )


def test_grouped_samples_survive_df_roundtrip():
    """
    Verify that sample groups (aggregate row + member rows) survive
    serialization to DataFrame and deserialization back.
    """
    original = _make_grouped_violin_data()

    section = next(iter(original.dt.section_by_id.values()))
    assert SampleGroup("SampleA") in section.rows_by_sgroup
    assert len(section.rows_by_sgroup[SampleGroup("SampleA")]) == 3
    assert section.rows_by_sgroup[SampleGroup("SampleA")][0].sample == SampleName("SampleA")
    assert section.rows_by_sgroup[SampleGroup("SampleA")][0].data[ColumnKey("reads")].raw == 20000

    df = original.to_df()

    assert "row_sample" in df.columns
    group_a_rows = df.filter(pl.col("sample") == "SampleA")
    row_samples = sorted(group_a_rows.get_column("row_sample").unique().to_list())
    assert row_samples == ["SampleA", "SampleA R1", "SampleA R2"]

    reconstructed = ViolinPlotInputData.from_df(df, original.pconfig, original.anchor)
    section_r = next(iter(reconstructed.dt.section_by_id.values()))

    assert SampleGroup("SampleA") in section_r.rows_by_sgroup
    group_a = section_r.rows_by_sgroup[SampleGroup("SampleA")]
    assert len(group_a) == 3

    row_sample_names = [str(r.sample) for r in group_a]
    assert "SampleA" in row_sample_names
    assert "SampleA R1" in row_sample_names
    assert "SampleA R2" in row_sample_names

    agg_row = next(r for r in group_a if str(r.sample) == "SampleA")
    assert agg_row.data[ColumnKey("reads")].raw == 20000

    r1_row = next(r for r in group_a if str(r.sample) == "SampleA R1")
    assert r1_row.data[ColumnKey("reads")].raw == 10000

    assert SampleGroup("SampleB") in section_r.rows_by_sgroup
    assert len(section_r.rows_by_sgroup[SampleGroup("SampleB")]) == 1


@pytest.mark.parametrize("merge", ["merge", "_merge_df"])
def test_grouped_samples_survive_merge(merge):
    """
    Verify that merging two ViolinPlotInputData objects with grouped samples
    preserves the group hierarchy and resolved values.
    """
    data1 = _make_grouped_violin_data()

    pconfig = TableConfig(id="test_grouped", title="Test Grouped Table")
    anchor = plot_anchor(pconfig)
    table_anchor = Anchor(f"{anchor}_table")

    grouped_data2: dict = {
        SectionKey("section1"): {
            SampleGroup("SampleC"): [
                InputRow(sample=SampleName("SampleC"), data={"reads": 30000, "quality": 38.0}),
                InputRow(sample=SampleName("SampleC R1"), data={"reads": 15000, "quality": 37.0}),
                InputRow(sample=SampleName("SampleC R2"), data={"reads": 15000, "quality": 39.0}),
            ],
        }
    }
    headers: dict = {
        SectionKey("section1"): {
            ColumnKey("reads"): {"title": "Total Reads"},
            ColumnKey("quality"): {"title": "Quality"},
        }
    }
    dt2 = table_object.DataTable.create(
        data=grouped_data2,
        table_id=pconfig.id,
        table_anchor=table_anchor,
        pconfig=pconfig.model_copy(),
        headers=headers,
    )
    data2 = ViolinPlotInputData(
        dt=dt2,
        plot_type=PlotType.VIOLIN,
        pconfig=pconfig,
        anchor=anchor,
        show_table_by_default=True,
        creation_date=datetime.now() + timedelta(seconds=1),
    )

    merged = getattr(ViolinPlotInputData, merge)(data1, data2)

    section = next(iter(merged.dt.section_by_id.values()))

    assert SampleGroup("SampleA") in section.rows_by_sgroup
    group_a = section.rows_by_sgroup[SampleGroup("SampleA")]
    assert len(group_a) == 3
    agg_a = next(r for r in group_a if str(r.sample) == "SampleA")
    assert agg_a.data[ColumnKey("reads")].raw == 20000

    assert SampleGroup("SampleC") in section.rows_by_sgroup
    group_c = section.rows_by_sgroup[SampleGroup("SampleC")]
    assert len(group_c) == 3
    agg_c = next(r for r in group_c if str(r.sample) == "SampleC")
    assert agg_c.data[ColumnKey("reads")].raw == 30000


def _merge_inputs(plot_type: PlotType) -> tuple[Any, Any]:
    """Old and new inputs of one plot, with a sample in both runs and one only in each"""
    old_date, new_date = datetime.now() - timedelta(days=1), datetime.now()
    if plot_type == PlotType.LINE:
        line_pconfig = LinePlotConfig(id="merge_line", title="Line", data_labels=["Reads", "Bases"])

        def line(data: list[dict[str, list]], date: datetime) -> LinePlotNormalizedInputData:
            return LinePlotNormalizedInputData(
                anchor=Anchor("merge_line"),
                plot_type=plot_type,
                data=[[Series(name=s, pairs=pairs) for s, pairs in ds.items()] for ds in data],
                pconfig=line_pconfig,
                sample_names=[SampleName(s) for ds in data for s in ds],
                creation_date=date,
            )

        return (
            line([{"S1": [(0, 1), (1, 2)], "S2": [(0, 2.5)]}, {"S1": [(0, float("nan"))]}], old_date),
            line([{"S1": [(0, 5), (1, 6)], "S3": [(0, 3)]}, {"S3": [(0, 7)]}], new_date),
        )
    if plot_type == PlotType.BAR:
        cats = {CatName("c1"): CatConf(name="C1"), CatName("c2"): CatConf(name="C2", color="#ff0000")}
        bar_pconfig = BarPlotConfig(id="merge_bar", title="Bar")

        def bar(data: dict, date: datetime) -> BarPlotInputData:
            return BarPlotInputData(
                anchor=Anchor("merge_bar"),
                plot_type=plot_type,
                data=[data],
                cats=[cats],
                pconfig=bar_pconfig,
                creation_date=date,
            )

        return (
            bar({"S1": {"c1": 10, "c2": 1.5}, "S2": {"c1": 20, "c2": float("nan")}}, old_date),
            bar({"S1": {"c1": 30, "c2": 35}, "S3": {"c1": 40, "c2": 45}}, new_date),
        )
    if plot_type == PlotType.BOX:
        old_box = BoxPlotInputData.create({"S1": [1.0, 2.0], "S2": [3.0]}, {"id": "merge_box", "title": "Box"})
        new_box = BoxPlotInputData.create({"S1": [5.0, 6.0], "S3": [7.0]}, {"id": "merge_box", "title": "Box"})
        old_box.creation_date, new_box.creation_date = old_date, new_date
        return old_box, new_box
    if plot_type == PlotType.SCATTER:
        old_scatter = ScatterNormalizedInputData.create(
            {"S1": [{"x": 1, "y": 2.5}], "S2": [{"x": 3, "y": 4}]}, {"id": "merge_scatter", "title": "Scatter"}
        )
        new_scatter = ScatterNormalizedInputData.create(
            {"S1": [{"x": 5, "y": 6}, {"x": 7, "y": 8}], "S3": [{"x": 9, "y": 10}]},
            {"id": "merge_scatter", "title": "Scatter"},
        )
        old_scatter.creation_date, new_scatter.creation_date = old_date, new_date
        return old_scatter, new_scatter
    assert plot_type == PlotType.VIOLIN
    old_violin, new_violin = _make_grouped_violin_data(), _make_grouped_violin_data()
    section = new_violin.dt.section_by_id[next(iter(new_violin.dt.section_by_id))]
    del section.rows_by_sgroup[SampleGroup("SampleB")]
    section.rows_by_sgroup[SampleGroup("SampleA")][0].data[ColumnKey("reads")] = table_object.Cell(
        raw=1, mod=1, fmt="1"
    )
    old_violin.creation_date, new_violin.creation_date = old_date, new_date
    return old_violin, new_violin


def _comparable(inputs: NormalizedPlotInputData) -> Any:
    """Model dump without the creation date, NaN made comparable, and the point index the DataFrame merge adds"""

    def norm(o: Any) -> Any:
        if isinstance(o, float) and math.isnan(o):
            return "NaN"
        if isinstance(o, dict):
            return {k: norm(v) for k, v in o.items() if k != "idx"}
        if isinstance(o, (list, tuple)):
            return [norm(v) for v in o]
        return o

    return norm(inputs.model_dump(exclude={"creation_date"}))


@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("plot_type", [PlotType.LINE, PlotType.BAR, PlotType.BOX, PlotType.SCATTER, PlotType.VIOLIN])
def test_merge_matches_dataframe_merge(plot_type, swap):
    """The model merge gives what the DataFrame merge gives, for either order of runs"""
    old, new = _merge_inputs(plot_type)
    if swap:
        if plot_type in (PlotType.BOX, PlotType.VIOLIN):
            pytest.skip("the DataFrame merge of these picks the newer run by date, not by argument")
        old, new = new, old
    cls = type(new)
    by_df = cls._merge_df(copy.deepcopy(old), copy.deepcopy(new))
    by_model = cls.merge(copy.deepcopy(old), copy.deepcopy(new))
    assert _comparable(by_model) == _comparable(by_df)


def test_merge_keeps_values_types_and_order():
    """Unlike the DataFrame merge: None and int values survive, and old samples come first in a fixed order"""
    old, new = _merge_inputs(PlotType.BAR)
    merged = BarPlotInputData.merge(old, new)
    assert list(merged.data[0]) == ["S2", "S1", "S3"]
    s1 = merged.data[0][SampleName("S1")]
    assert s1 == {"c1": 30, "c2": 35} and isinstance(s1[CatName("c1")], int)
    assert list(merged.cats[0]) == ["c1", "c2"]

    old, new = _merge_inputs(PlotType.LINE)
    old.data[0][1] = Series(name="S2", pairs=[(0, None)])
    merged_line = LinePlotNormalizedInputData.merge(old, new)
    assert [[s.name for s in ds] for ds in merged_line.data] == [["S1", "S2", "S3"], ["S1", "S3"]]
    assert merged_line.data[0][1].pairs == [(0, None)]
    assert merged_line.sample_names == ["S1", "S2", "S3"]

    old_scatter, new_scatter = _merge_inputs(PlotType.SCATTER)
    old_scatter.datasets[0]["S2"] = {"x": 3, "y": None, "size": 5}
    merged_scatter = ScatterNormalizedInputData.merge(old_scatter, new_scatter)
    assert merged_scatter.datasets[0]["S2"] == {"x": 3, "y": None, "size": 5}


def test_box_merge_replaces_whole_samples():
    """The new run's values replace all of a sample's values"""
    old, new = _merge_inputs(PlotType.BOX)
    old.list_of_data_by_sample = [{"S1": [1.0, 2.0, 3.0], "S2": [3.0]}]
    merged = BoxPlotInputData.merge(old, new)
    assert merged.list_of_data_by_sample == [{"S1": [5.0, 6.0], "S2": [3.0], "S3": [7.0]}]


def test_table_merge_keeps_duplicate_sample_rows():
    """Rows of a sample that has more than one are kept, and the new run's rows replace them"""

    def table(rows: list[tuple[str, dict]]) -> ViolinPlotInputData:
        return ViolinPlotInputData.create_from_sections(
            {SectionKey("s"): {SampleGroup("G"): [InputRow(sample=SampleName(s), data=d) for s, d in rows]}},
            {SectionKey("s"): {ColumnKey("x"): {}, ColumnKey("y"): {}}},
            TableConfig(id="dups", title="Dups"),
        )

    def rows(merged: ViolinPlotInputData) -> list[tuple[str, dict]]:
        section = next(iter(merged.dt.section_by_id.values()))
        return [(r.sample, {k: c.raw for k, c in r.data.items()}) for r in section.rows_by_sgroup[SampleGroup("G")]]

    old = table([("S", {"x": 1.0}), ("S", {"x": 2.0}), ("U", {"x": 4.0})])
    assert rows(ViolinPlotInputData.merge(old, table([("T", {"y": 3.0}), ("U", {"y": 5.0})]))) == [
        ("S", {"x": 1.0}),
        ("S", {"x": 2.0}),
        ("U", {"x": 4.0, "y": 5.0}),
        ("T", {"y": 3.0}),
    ]
    assert rows(ViolinPlotInputData.merge(old, table([("S", {"y": 3.0})]))) == [
        ("S", {"y": 3.0}),
        ("U", {"x": 4.0}),
    ]


@pytest.mark.parametrize("plot_type", [PlotType.BAR, PlotType.BOX])
def test_loaded_runs_merge_oldest_first(plot_type, monkeypatch):
    """A sample takes its values from the newest run that has it, whatever order the files load in"""
    monkeypatch.setattr(report, "plot_input_data", {})
    base = datetime(2026, 1, 1)

    def run(values: dict[str, float]) -> NormalizedPlotInputData:
        if plot_type == PlotType.BAR:
            return BarPlotInputData.create({s: {"c": v} for s, v in values.items()}, None, {"id": "runs", "title": "T"})
        return BoxPlotInputData.create({s: [v] for s, v in values.items()}, {"id": "runs", "title": "T"})

    loader = LoadMultiqcData.__new__(LoadMultiqcData)
    loader.plot_inputs = {}
    for day, values in [(10, {"S1": 10.0}), (5, {"S1": 5.0, "S2": 5.0}), (7, {"S2": 7.0})]:
        inputs = run(values)
        inputs.creation_date = base + timedelta(days=day)
        loader._add_plot_input(Anchor("runs"), inputs)
    loader._merge_plot_inputs()
    merged = report.plot_input_data[Anchor("runs")]
    if plot_type == PlotType.BAR:
        assert isinstance(merged, BarPlotInputData)
        assert {s: d[CatName("c")] for s, d in merged.data[0].items()} == {"S1": 10.0, "S2": 7.0}
    else:
        assert isinstance(merged, BoxPlotInputData)
        assert merged.list_of_data_by_sample == [{"S1": [10.0], "S2": [7.0]}]


def test_loaded_raw_data_merges_oldest_first(monkeypatch):
    monkeypatch.setattr(report, "loaded_raw_data", {})
    loader = LoadMultiqcData.__new__(LoadMultiqcData)
    loader.raw_by_run = []
    for day, values in [(10, {"S1": 10}), (5, {"S1": 5, "S2": 5}), (7, {"S2": 7})]:
        data = {s: {"v": v} for s, v in values.items()}
        record = RawRecord(id="mod", section="main", shape="sample_scalar", source_key="multiqc_mod", data=data)
        loader.raw_by_run.append((datetime(2026, 1, day, tzinfo=timezone.utc), [record]))
    loader._merge_raw()
    assert report.loaded_raw_data[("mod", "main")][1].data == {"S1": {"v": 10}, "S2": {"v": 7}}

    # Also when an older run is loaded by a later parse_logs call
    loader.raw_by_run = [
        (
            datetime(2026, 1, 1, tzinfo=timezone.utc),
            [record.model_copy(update={"data": {"S1": {"v": 1}, "S3": {"v": 1}}})],
        )
    ]
    loader._merge_raw()
    assert report.loaded_raw_data[("mod", "main")][1].data == {"S1": {"v": 10}, "S2": {"v": 7}, "S3": {"v": 1}}


def test_grouped_samples_parquet_roundtrip(tmp_path):
    """
    End-to-end test: write grouped sample data to parquet, load it back,
    and verify group hierarchy and resolved values are preserved.
    """
    original = _make_grouped_violin_data()
    original.save_to_parquet()

    flush_to_parquet()
    parquet_path = tmp_dir.parquet_file()
    assert parquet_path.exists()

    df = pl.read_parquet(parquet_path)
    plot_input_rows = df.filter((pl.col("type") == "plot_input") & (pl.col("anchor") == str(original.anchor)))
    assert plot_input_rows.height == 1

    plot_input_json = json.loads(plot_input_rows.get_column("plot_input_data")[0])
    loaded = create_plot_input_data_only(plot_input_json)
    assert isinstance(loaded, ViolinPlotInputData)

    section = next(iter(loaded.dt.section_by_id.values()))
    assert SampleGroup("SampleA") in section.rows_by_sgroup
    group_a = section.rows_by_sgroup[SampleGroup("SampleA")]
    assert len(group_a) == 3
    agg = next(r for r in group_a if str(r.sample) == "SampleA")
    assert agg.data[ColumnKey("reads")].raw == 20000


def test_rerun_in_same_dir_no_duplicate_modules(tmp_path, monkeypatch):
    """Running twice in one directory picks up the first run's parquet.

    Fresh custom content must replace, not duplicate, those modules.
    """
    for i in range(1, 6):
        (tmp_path / f"plot{i}_mqc.png").touch()
    # Run twice from the same directory, as in the original issue
    monkeypatch.chdir(tmp_path)

    multiqc.run(tmp_path, cfg=ClConfig(output_dir=tmp_path, filename="run1", force=True))
    multiqc.run(tmp_path, cfg=ClConfig(output_dir=tmp_path, filename="run2", force=True))

    html = (tmp_path / "run2.html").read_text()
    for i in range(1, 6):
        assert html.count(f'id="mqc-module-section-plot{i}"') == 1


def test_wide_tables_merge_keeps_samples_missing_from_earlier_tables():
    from multiqc.core.plot_data_store import wide_table_to_parquet

    def wide_df(samples, metric):
        return pl.DataFrame(
            {
                "anchor": [""] * len(samples),
                "type": ["table_row"] * len(samples),
                "creation_date": [datetime(2024, 1, 1)] * len(samples),
                "plot_type": [None] * len(samples),
                "plot_input_data": [None] * len(samples),
                "sample": samples,
                metric: [1.0] * len(samples),
            },
            schema_overrides={"plot_type": pl.Utf8, "plot_input_data": pl.Utf8},
        )

    wide_table_to_parquet(wide_df(["s1", "s2"], "t1 / x"), {ColumnKey("t1 / x")})
    wide_table_to_parquet(wide_df(["s2", "s3"], "t2 / y"), {ColumnKey("t2 / y")})
    flush_to_parquet()

    rows = pl.read_parquet(tmp_dir.parquet_file()).filter(pl.col("type") == "table_row").sort("sample")
    assert rows.get_column("sample").to_list() == ["s1", "s2", "s3"]
    assert rows.get_column("creation_date").null_count() == 0
    assert rows.get_column("t1 / x").to_list() == [1.0, 1.0, None]
    assert rows.get_column("t2 / y").to_list() == [None, 1.0, 1.0]


def test_wide_df_infers_schema_from_all_rows():
    section: dict = {f"s{i:03}": {"a": 1.0} for i in range(150)}
    section["s999"] = {"a": 1.0, "late": 3.0}
    inputs = ViolinPlotInputData.create_from_sections(
        data={SectionKey("A"): section},
        headers={SectionKey("A"): {ColumnKey("a"): {}, ColumnKey("late"): {}}},
        pconfig={"id": "tbl", "title": "T"},
    )
    df, _ = inputs.to_wide_df()
    assert df.filter(pl.col("sample") == "s999").get_column("tbl / late").to_list() == [3.0]


def test_wide_df_keeps_shared_column_keys_in_their_own_section():
    inputs = ViolinPlotInputData.create_from_sections(
        data={SectionKey("A"): {"s1": {"x": 5.0}, "s2": {"x": 6.0}}, SectionKey("B"): {"s1": {"x": 7.0}}},
        headers={
            SectionKey("A"): {ColumnKey("x"): {"namespace": "ns_a"}},
            SectionKey("B"): {ColumnKey("x"): {"namespace": "ns_b"}},
        },
        pconfig={"id": "tbl", "title": "T"},
    )
    df, _ = inputs.to_wide_df()
    df = df.sort("sample")
    assert df.get_column("tbl / ns_a / x").to_list() == [5.0, 6.0]
    assert df.get_column("tbl / ns_b / x").to_list() == [7.0, None]


def test_rerun_parquet_follows_module_order(tmp_path):
    """Modules loaded from multiqc.parquet should be placed by top_modules / module order like freshly run ones."""
    from multiqc import report

    samtools_dir = tmp_path / "samtools"
    samtools_dir.mkdir()
    (samtools_dir / "s1.flagstat").write_text(
        "1000 + 0 in total (QC-passed reads + QC-failed reads)\n"
        "0 + 0 secondary\n"
        "0 + 0 supplementary\n"
        "0 + 0 duplicates\n"
        "950 + 0 mapped (95.00% : N/A)\n"
        "1000 + 0 paired in sequencing\n"
        "500 + 0 read1\n"
        "500 + 0 read2\n"
        "900 + 0 properly paired (90.00% : N/A)\n"
        "940 + 0 with itself and mate mapped\n"
        "10 + 0 singletons (1.00% : N/A)\n"
        "0 + 0 with mate mapped to a different chr\n"
        "0 + 0 with mate mapped to a different chr (mapQ>=5)\n"
    )
    featurecounts_dir = tmp_path / "featurecounts"
    featurecounts_dir.mkdir()
    (featurecounts_dir / "s1.featureCounts.summary").write_text(
        "Status\ts1.bam\nAssigned\t800\nUnassigned_Unmapped\t50\nUnassigned_NoFeatures\t150\n"
    )

    run_a_dir = tmp_path / "run_a"
    multiqc.run(samtools_dir, cfg=ClConfig(output_dir=run_a_dir, strict=True))
    parquet = run_a_dir / "multiqc_data" / "multiqc.parquet"

    # Default module order: featurecounts comes before samtools
    multiqc.reset()
    multiqc.parse_logs(featurecounts_dir, parquet, strict=True)
    assert [m.id for m in report.modules] == ["featurecounts", "samtools"]

    # top_modules moves samtools to the top
    multiqc.reset()
    config_file = tmp_path / "top_samtools.yaml"
    config_file.write_text("top_modules:\n  - samtools\n")
    multiqc.parse_logs(featurecounts_dir, parquet, config_files=[config_file], strict=True)
    assert [m.id for m in report.modules] == ["samtools", "featurecounts"]

    # Repeated modules are placed by anchor, not just by module id
    multiqc.reset()
    config_file = tmp_path / "repeated.yaml"
    config_file.write_text(
        "module_order:\n"
        "  - samtools:\n      anchor: samtools_a\n"
        "  - featurecounts\n"
        "  - samtools:\n      anchor: samtools_b\n"
    )
    run_b_dir = tmp_path / "run_b"
    multiqc.run(
        samtools_dir, featurecounts_dir, cfg=ClConfig(output_dir=run_b_dir, config_files=[config_file], strict=True)
    )
    multiqc.reset()
    multiqc.parse_logs(run_b_dir / "multiqc_data" / "multiqc.parquet", config_files=[config_file], strict=True)
    assert [m.anchor for m in report.modules] == ["samtools_a", "featurecounts", "samtools_b"]


@pytest.mark.parametrize("tz", [timezone(timedelta(hours=-5)), ZoneInfo("America/New_York")])
@pytest.mark.parametrize("parquet_format", ["long", "wide"])
def test_parquet_creation_date_is_utc_on_every_row(parquet_format, tz, monkeypatch):
    monkeypatch.setattr(config, "parquet_format", parquet_format)
    report.creation_date = datetime(2026, 12, 20, 9, 39, tzinfo=tz)
    ViolinPlotInputData.create_from_sections(
        data={SectionKey("A"): {"s1": {"x": 1.0}}},
        headers={SectionKey("A"): {ColumnKey("x"): {}}},
        pconfig={"id": "tbl", "title": "T"},
    ).save_to_parquet()
    save_report_metadata()

    df = pl.read_parquet(tmp_dir.parquet_file())
    assert set(df.get_column("type")) == {
        "plot_input",
        "table_row" if parquet_format == "wide" else "plot_input_row",
        "run_metadata",
    }
    assert df.get_column("creation_date").unique().to_list() == [datetime(2026, 12, 20, 14, 39)]


@pytest.mark.parametrize("fn", ["multiqc.parquet", "multiqc.jsonl.gz"])
def test_rerun_keeps_current_creation_date(data_dir, tmp_path, fn):
    """The report date is the time of the new run, not of the loaded parquet's run (#3858)."""
    from multiqc import report

    run_a_dir = tmp_path / "run_a"
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json", cfg=ClConfig(output_dir=run_a_dir, strict=True, make_report=False)
    )

    multiqc.reset()
    started = report.creation_date
    multiqc.parse_logs(run_a_dir / "multiqc_data" / fn, strict=True)

    assert report.creation_date == started
    assert report.plot_input_data
    assert all(p.creation_date < started for p in report.plot_input_data.values())
    created_at = datetime.fromisoformat(data_export._run().created_at.replace("Z", "+00:00"))
    assert created_at == started.replace(microsecond=0)


def test_rerun_on_data_dir_logs_hint(data_dir, tmp_path, caplog, request):
    """A multiqc_data/ passed as a search path is still skipped, with a hint to pass the data file instead."""
    run_a_dir = tmp_path / "run_a"
    multiqc.run(data_dir / "modules/fastp/SAMPLE.json", cfg=ClConfig(output_dir=run_a_dir, strict=True))
    hint = f"Skipping '{run_a_dir / 'multiqc_data'}': to load data from an earlier MultiQC run, pass the file instead: {run_a_dir / 'multiqc_data' / 'multiqc.jsonl.gz'}, {run_a_dir / 'multiqc_data' / 'multiqc.parquet'}"
    # multiqc.run() stops its logger propagating to the root logger, where caplog listens.
    report_logger = logging.getLogger("multiqc.report")
    report_logger.addHandler(caplog.handler)
    request.addfinalizer(lambda: report_logger.removeHandler(caplog.handler))

    caplog.clear()
    result = multiqc.run(run_a_dir / "multiqc_data", cfg=ClConfig(output_dir=tmp_path / "run_b", strict=True))
    assert result.message == "No analysis results found"
    assert [r.levelname for r in caplog.records if r.getMessage() == hint] == ["WARNING"]

    caplog.clear()
    multiqc.run(
        run_a_dir / "multiqc_data",
        data_dir / "modules/fastp/SAMPLE.json",
        cfg=ClConfig(output_dir=tmp_path / "run_c", strict=True),
    )
    assert [r.levelname for r in caplog.records if r.getMessage() == hint] == ["WARNING"]

    caplog.clear()
    multiqc.run(run_a_dir, cfg=ClConfig(output_dir=tmp_path / "run_d", strict=True))
    assert "to load data from an earlier MultiQC run" not in caplog.text
