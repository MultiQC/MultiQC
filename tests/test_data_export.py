import gzip
import json
from pathlib import Path

import jsonschema

import multiqc
from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule
from multiqc.core import data_export
from multiqc.core.update_config import ClConfig
from multiqc.plots import bargraph, box, heatmap, linegraph, scatter
from multiqc.plots.table_object import InputRow
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import Anchor, ColumnKey, SampleGroup, SampleName, SectionKey

SCHEMA_FILE = Path(data_export.__file__).parent.parent / "schemas" / "multiqc-json-v2.json"
RECORD_ORDER = [
    "header",
    "module",
    "software_versions",
    "data_sources",
    "table",
    "table_rows",
    "plot",
    "plot_data",
    "end",
]


def read_jsonl(path: Path) -> list[dict]:
    """Read records, checking each line against the committed schema and the line prefix rule"""
    validator = jsonschema.Draft202012Validator(json.loads(SCHEMA_FILE.read_text()))
    with gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8") as f:
        lines = f.read().splitlines()
    records = [json.loads(line) for line in lines]
    for line, record in zip(lines, records, strict=True):
        validator.validate(record)
        data_export.record_adapter.validate_python(record)
        assert line.startswith(f'{{"type":"{record["type"]}","id":"{record["id"]}"')
    assert [r["type"] for r in records] == sorted((r["type"] for r in records), key=RECORD_ORDER.index)
    return records


def test_report_state_maps_plots_and_general_stats_to_modules(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "bars_mqc.tsv").write_text("# plot_type: 'bargraph'\n# id: 'my_bars'\nSample\ta\nsample_a\t1\n")
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json", tmp_path, cfg=ClConfig(output_dir=tmp_path / "out", strict=True)
    )

    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)

    assert report.general_stats_modules == {"fastp": "fastp", "custom_content": "custom_content"}

    module_by_plot = {s.plot_anchor: s.module_anchor for m in report.modules for s in m.sections if s.plot_anchor}
    assert "general_stats_table" in report.current_plot_inputs
    assert {module_by_plot.get(a) for a in report.current_plot_inputs} == {"fastp", "my_bars", None}


def test_module_provenance_survives_parquet_rerun(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "bars_mqc.tsv").write_text("# plot_type: 'bargraph'\n# id: 'my_bars'\nSample\ta\nsample_a\t1\n")
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json", tmp_path, cfg=ClConfig(output_dir=tmp_path / "run_a", strict=True)
    )
    gs_modules = dict(report.general_stats_modules)
    ds_modules = dict(report.data_sources_modules)
    assert ds_modules["fastp"] == "fastp"

    multiqc.run(
        tmp_path / "run_a" / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(output_dir=tmp_path / "run_b", strict=True),
    )
    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)
    assert report.general_stats_modules == gs_modules
    assert report.data_sources_modules == ds_modules


def test_jsonl_export(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "tbl_mqc.tsv").write_text("# plot_type: 'table'\n# id: 'my_table'\nSample\tm\nsample_a\t1\n")
    (tmp_path / "bars_mqc.tsv").write_text("# plot_type: 'bargraph'\n# id: 'my_bars'\nSample\ta\nsample_a\t1\n")
    (tmp_path / "config.yaml").write_text(
        "remove_sections: [fastp_top_overrepresented_sequences, fastp-duprates]\n"
        "report_header_info: [{Date: 2024-01-01}]\n"
        "software_versions: {my_tool: '1.0'}\n"
    )
    out = tmp_path / "out" / "multiqc_data"
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",
        tmp_path,
        cfg=ClConfig(output_dir=tmp_path / "out", strict=True, config_files=[tmp_path / "config.yaml"]),
    )
    assert {"fastp_top_overrepresented_sequences_table", "fastp-duprates-plot"} <= report.current_plot_inputs.keys()
    assert (out / "multiqc_data.json").exists()

    records = read_jsonl(out / "multiqc.jsonl.gz")
    header, end = records[0], records[-1]
    assert header["id"] == header["run"]["id"] == end["id"] == report.report_uuid
    assert header["run"]["created_at"].endswith("Z")
    assert header["run"]["header_info"] == [{"Date": "2024-01-01"}]
    assert header["includes"] == ["report", "tables", "plots"]
    assert end["records"] == len(records) - 1

    by_type: dict[str, list[dict]] = {}
    for r in records:
        by_type.setdefault(r["type"], []).append(r)
    # The general stats columns of custom content belong to a module that is not in the report
    assert by_type["module"][-1] == {
        "type": "module",
        "id": "custom_content",
        "module_id": "custom_content",
        "name": "Custom content",
        "origin": "multiqc",
        "custom_content": True,
        "versions": {},
    }
    assert [r["versions"] for r in by_type["software_versions"]] == [{"my_tool": {"my_tool": ["1.0"]}}]
    assert by_type["data_sources"][0] == {
        "type": "data_sources",
        "id": "fastp",
        "sources": {"all_sections": {"smalltest_S10": str(data_dir / "modules/fastp/SAMPLE.json")}},
    }
    assert {r["id"] for r in by_type["table"]} == {"general_stats_table", "my_table-section-plot"}
    gs = next(r for r in by_type["table"] if r["id"] == "general_stats_table")
    assert {key: section["module"] for key, section in gs["sections"].items()} == {
        "fastp": "fastp",
        "custom_content": "custom_content",
    }
    cc_rows = next(r for r in by_type["table_rows"] if r["section"] == "custom_content")
    assert cc_rows["rows"] == {"sample_a": [1]}
    assert {r["id"]: (r["plot_type"], r["module"]) for r in by_type["plot"]} == {
        "fastp_filtered_reads_plot": ("bar plot", "fastp"),
        "fastp-seq-quality-plot": ("x/y line", "fastp"),
        "fastp-seq-content-gc-plot": ("x/y line", "fastp"),
        "fastp-seq-content-n-plot": ("x/y line", "fastp"),
        "fastp_overrepresented_sequences_plot": ("bar plot", "fastp"),
        "my_bars-section-plot": ("bar plot", "my_bars"),
    }
    assert {r["id"] for r in by_type["plot_data"]} == {r["id"] for r in by_type["plot"]}

    # An interactive rerun with exclude_modules hides modules instead of removing them
    hidden = {"fastp", "my_table"}
    for m in report.modules:
        m.hidden = m.anchor in hidden
    expected = {
        (r["type"], r["id"])
        for r in records
        if r["type"] in ("module", "plot") and r.get("module", r["id"]) not in hidden
    }
    rerun = list(data_export.iter_records())
    assert {(r.type, r.id) for r in rerun if r.type in ("module", "table", "plot")} == expected | {
        ("table", "general_stats_table")
    }
    gs_rerun = next(r for r in rerun if isinstance(r, data_export.TableRecord) and r.id == "general_stats_table")
    assert list(gs_rerun.sections) == ["custom_content"]
    assert {
        r.section for r in rerun if isinstance(r, data_export.TableRowsRecord) and r.id == "general_stats_table"
    } == {"custom_content"}


def test_jsonl_table_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "data_json_compress", False)
    inputs = ViolinPlotInputData.create_from_sections(
        data={
            SectionKey("A"): {
                SampleGroup("g1"): [
                    InputRow(sample=SampleName("g1"), data={"x": 1, "pct": 0.5, "s": "a"}),
                    InputRow(sample=SampleName("g1_r2"), data={"x": 2, "pct": float("nan")}),
                ],
                SampleGroup("s3"): [InputRow(sample=SampleName("s3"), data={"x": 3.5})],
            }
        },
        headers={
            SectionKey("A"): {
                ColumnKey("x"): {},
                ColumnKey("pct"): {"modify": lambda v: v * 100},
                ColumnKey("s"): {"format": lambda v: f"<b>{v}</b>"},
            }
        },
        pconfig={"id": "general_stats_table", "title": "T"},
    )
    report.current_plot_inputs = {inputs.anchor: inputs}
    report.plot_by_id = {inputs.anchor: "<table>"}

    chunked = read_jsonl(data_export.write_jsonl(tmp_path, chunk_size=1))
    table = next(r for r in chunked if r["type"] == "table")
    section = table["sections"]["A"]
    assert section["column_order"] == ["x", "pct", "s"]
    assert {k: (c["dtype"], c["modified"]) for k, c in section["columns"].items()} == {
        "x": ("float", False),
        "pct": ("float", True),
        "s": ("str", False),
    }

    row_records = [r for r in chunked if r["type"] == "table_rows"]
    assert len(row_records) == 3
    assert [r["rows"] for r in row_records] == [
        {"g1": [1, 0.5, "a"]},
        {"g1_r2": [2, None, None]},
        {"s3": [3.5, None, None]},
    ]
    assert [r.get("groups") for r in row_records] == [None, {"g1_r2": "g1"}, None]
    assert row_records[0]["display"] == {
        "pct": {"g1": {"mod": 50.0, "fmt": "50.0"}},
        "s": {"g1": {"mod": "a", "fmt": "<b>a</b>"}},
    }
    assert "display" not in row_records[1]  # NaN is left alone by modify

    unchunked = [r for r in read_jsonl(data_export.write_jsonl(tmp_path)) if r["type"] == "table_rows"]
    assert len(unchunked) == 1
    assert unchunked[0]["rows"] == {k: v for r in row_records for k, v in r["rows"].items()}

    monkeypatch.setattr(config, "data_json_include", ["report"])
    assert {r["type"] for r in read_jsonl(data_export.write_jsonl(tmp_path))} == {"header", "software_versions", "end"}


def test_jsonl_plots(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "data_json_compress", False)
    mod = BaseMultiqcModule(name="Mod", anchor=Anchor("mod"))
    for plot in [
        bargraph.plot(
            [{"s1": {"a": 1}, "s2": {"a": 2, "b": 3}}, {"s1": {"c": 1}}],
            [["a", "b"], ["c"]],
            {
                "id": "bar",
                "title": "Bar",
                "data_labels": ["A", "B"],
                "sample_groups": {"g": [["s1", "s1"], ["s2", "x"]]},
            },
        ),
        linegraph.plot(
            {"s1": {1: 2.0, 2: float("nan")}, "s2": {1: 3.0}},
            {"id": "line", "title": "Line", "extra_series": {"name": "ref", "pairs": [[1, 5]]}},
        ),
        box.plot({"s1": [1, 2, float("nan")], "s2": [3]}, {"id": "box", "title": "Box"}),
        heatmap.plot([[1, float("nan")], [None, 2]], ["x1", "x2"], ["s1", "s2"], {"id": "heat", "title": "Heat"}),
        scatter.plot({"s1": {"x": 1, "y": float("nan")}, "s2": [{"x": 2, "y": 3}]}, {"id": "scatter", "title": "S"}),
    ]:
        mod.add_section(plot=plot)
    report.modules = [mod]

    chunked = read_jsonl(data_export.write_jsonl(tmp_path, chunk_size=1))
    plots = {r["id"]: r for r in chunked if r["type"] == "plot"}
    assert {k: (r["plot_type"], r["module"], r["pconfig"]["title"]) for k, r in plots.items()} == {
        "bar": ("bar plot", "mod", "Bar"),
        "line": ("x/y line", "mod", "Line"),
        "box": ("box plot", "mod", "Box"),
        "heat": ("heatmap", "mod", "Heat"),
        "scatter": ("scatter plot", "mod", "S"),
    }
    assert plots["bar"]["cats"] == [{"a": {"name": "a"}, "b": {"name": "b"}}, {"c": {"name": "c"}}]
    assert plots["heat"]["xcats"] == ["x1", "x2"]
    assert plots["line"]["pconfig"]["extra_series"]["name"] == "ref"

    data = [r for r in chunked if r["type"] == "plot_data"]
    assert [{k: v for k, v in r.items() if k != "type"} for r in data if r["id"] != "line"] == [
        {
            "id": "bar",
            "dataset": 0,
            "data": {"s1": {"a": 1, "b": None}},
            "group_labels": ["g"],
            "offset_groups": {"s1": "s1"},
        },
        {
            "id": "bar",
            "dataset": 0,
            "data": {"s2": {"a": 2, "b": 3}},
            "group_labels": ["g"],
            "offset_groups": {"s2": "x"},
        },
        {"id": "bar", "dataset": 1, "data": {"s1": {"c": 1}}, "group_labels": ["g"], "offset_groups": {"s1": "s1"}},
        {"id": "box", "dataset": 0, "data": {"s1": [1, 2, None]}},
        {"id": "box", "dataset": 0, "data": {"s2": [3]}},
        {"id": "heat", "dataset": 0, "data": [[1, None]], "ycats": ["s1"]},
        {"id": "heat", "dataset": 0, "data": [[None, 2]], "ycats": ["s2"]},
        {"id": "scatter", "dataset": 0, "data": {"s1": [{"x": 1, "y": None, "name": "s1"}]}},
        {"id": "scatter", "dataset": 0, "data": {"s2": [{"x": 2, "y": 3, "name": "s2"}]}},
    ]
    lines = [r["data"] for r in data if r["id"] == "line"]
    assert [[(s["name"], s["pairs"]) for s in chunk] for chunk in lines] == [
        [("s1", [[1, 2.0], [2, None]])],
        [("s2", [[1, 3]])],
    ]

    unchunked = [r for r in read_jsonl(data_export.write_jsonl(tmp_path)) if r["type"] == "plot_data"]
    assert len(unchunked) == 6
    joined: dict[tuple, dict | list] = {}
    for r in data:
        key = (r["id"], r["dataset"])
        prev = joined.get(key)
        joined[key] = (
            r["data"] if prev is None else {**prev, **r["data"]} if isinstance(prev, dict) else prev + r["data"]
        )
    assert joined == {(r["id"], r["dataset"]): r["data"] for r in unchunked}

    monkeypatch.setattr(config, "data_json_include", ["report", "tables"])
    assert not {"plot", "plot_data"} & {r["type"] for r in read_jsonl(data_export.write_jsonl(tmp_path))}


def test_jsonl_data_sources_follow_the_module_that_added_them():
    trimmed = BaseMultiqcModule(name="FastQC (trimmed)", anchor=Anchor("fastqc_trimmed"))
    raw = BaseMultiqcModule(name="FastQC", anchor=Anchor("fastqc"))
    trimmed.add_data_source(s_name="s1", path="/trimmed/s1.zip")
    raw.add_data_source(s_name="s2", path="/raw/s2.zip")
    trimmed.name = "Falco"
    report.modules = [trimmed, raw]
    records = [r for r in data_export.iter_records() if isinstance(r, data_export.DataSourcesRecord)]
    assert {r.id: r.sources for r in records} == {
        "fastqc_trimmed": {"all_sections": {"s1": "/trimmed/s1.zip"}},
        "fastqc": {"all_sections": {"s2": "/raw/s2.zip"}},
    }


def test_jsonl_schema_is_up_to_date():
    schema_file = Path(data_export.__file__).parent.parent / "schemas" / "multiqc-json-v2.json"
    assert json.loads(schema_file.read_text()) == data_export.json_schema(), (
        "Run scripts/generate_data_export_schema.py"
    )
