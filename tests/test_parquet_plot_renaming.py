import json

import polars as pl
import pytest

import multiqc
from multiqc import report
from multiqc.core.update_config import ClConfig
from multiqc.plots import heatmap, linegraph, scatter
from multiqc.types import Anchor


def _renamed_roundtrip(tmp_path, plot, replacements):
    module = multiqc.BaseMultiqcModule(name="Toy module", anchor=Anchor("toy"))
    module.add_section(name="Toy section", plot=plot)
    report.modules = [module]
    original = tmp_path / "original"
    multiqc.write_report(output_dir=original, no_version_check=True)

    replacement_file = tmp_path / "replace.tsv"
    replacement_file.write_text("".join(f"{old}\t{new}\n" for old, new in replacements.items()))
    output = tmp_path / "restored"
    result = multiqc.run(
        original / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(
            output_dir=output, strict=True, no_version_check=True, no_ai=True, replace_names=str(replacement_file)
        ),
    )
    assert result.sys_exit_code == 0
    df = pl.read_parquet(output / "multiqc_data" / "multiqc.parquet")
    payload = df.filter((pl.col("type") == "plot_input") & (pl.col("anchor") == plot.anchor))["plot_input_data"]
    return report.plot_by_id[plot.anchor], json.loads(payload.item())


def test_parquet_rename_scatter_point_names(tmp_path):
    plot = scatter.plot(
        {
            "first": {"x": -1, "y": -2},
            "single": {"x": 1, "y": 2},
            "multiple": [{"x": 3, "y": 4}, {"x": 5, "y": 6, "name": "control label"}],
        },
        {"id": "toy_scatter", "title": "Toy module: Scatter"},
    )
    restored, saved = _renamed_roundtrip(
        tmp_path, plot, {"first": "solo", "single": "solo", "multiple": "series", "control label": "changed label"}
    )
    assert restored.datasets[0].sample_names() == ["solo", "series", "control label"]
    assert saved["datasets"][0] == {
        "solo": [{"x": 1, "y": 2, "name": "solo"}],
        "series": [{"x": 3, "y": 4, "name": "series"}, {"x": 5, "y": 6, "name": "control label"}],
    }


def test_parquet_rename_line_samples_and_collisions(tmp_path):
    plot = linegraph.plot(
        {"first": {1: 1, 2: 2}, "last": {1: 3, 2: 4}, "other": {1: 5, 2: 6}},
        {
            "id": "toy_line",
            "title": "Toy module: Line",
            "extra_series": {"name": "reference label", "pairs": [(1, 9), (2, 9)]},
        },
    )
    restored, saved = _renamed_roundtrip(
        tmp_path, plot, {"first": "merged", "last": "merged", "other": "different", "reference label": "changed label"}
    )
    assert restored.all_sample_names() == saved["sample_names"] == ["merged", "different"]
    series = saved["data"][0]
    assert [line["pairs"] for line in series if line["name"] == "merged"] == [[[1, 3], [2, 4]]]
    assert any(line["name"] == "reference label" for line in series)
    assert not any(line["name"] == "changed label" for line in series)


@pytest.mark.parametrize("sample_axis", ["x", "y"])
def test_parquet_rename_heatmap_sample_axes(tmp_path, sample_axis):
    axes = {"x": ["only in heatmap", "fixed", 7], "y": ["only in heatmap", "fixed", 7]}
    # This name also occurs in the provenance, but on the non-sample axis it is a category label.
    report.data_sources["Toy module"]["all_sections"]["fixed"] = str(tmp_path / "toy.txt")
    rows = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
    plot = heatmap.plot(
        rows,
        axes["x"],
        axes["y"],
        {
            "id": "toy_heatmap",
            "title": "Toy module: Heatmap",
            "xcats_samples": sample_axis == "x",
            "ycats_samples": sample_axis == "y",
        },
    )
    restored, saved = _renamed_roundtrip(tmp_path, plot, {"only in heatmap": "shown", "fixed": "changed", "7": "seven"})
    axes[sample_axis] = ["shown", "changed", "seven"]
    assert saved["xcats"] == axes["x"]
    assert saved["ycats"] == axes["y"]
    assert restored.datasets[0].xcats == list(map(str, axes["x"]))
    assert restored.datasets[0].ycats == list(map(str, axes["y"]))
    assert restored.datasets[0].rows == saved["rows"] == rows
