import gzip
import json
import shutil
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import jsonschema
import pytest

import multiqc
from multiqc import config, report
from multiqc.base_module import BaseMultiqcModule
from multiqc.core import data_export, plugin_hooks
from multiqc.core.special_case_modules.load_multiqc_data import read_records
from multiqc.core.update_config import ClConfig
from multiqc.multiqc import run_cli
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
    "raw",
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
    # Plugin records can be anywhere after the header
    types = [r["type"] for r in records if not r["type"].startswith("x-")]
    assert types == sorted(types, key=RECORD_ORDER.index)
    return records


def write_jsonl(data_dir: Path, chunk_size: int = data_export.CHUNK_SIZE) -> Path:
    return data_export.export_jsonl(data_export.iter_records(chunk_size), data_dir)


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
    labels = dict(report.data_source_labels)
    assert labels["fastp"] == "fastp"

    multiqc.run(
        tmp_path / "run_a" / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(output_dir=tmp_path / "run_b", strict=True),
    )
    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)
    assert report.general_stats_modules == gs_modules
    assert report.data_source_labels == labels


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
    assert header["includes"] == ["report", "tables", "plots", "raw"]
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
    assert cc_rows["rows"] == [{"sample": "sample_a", "values": [1]}]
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

    chunked = read_jsonl(write_jsonl(tmp_path, chunk_size=1))
    table = next(r for r in chunked if r["type"] == "table")
    section = table["sections"]["A"]
    assert section["column_order"] == ["x", "pct", "s"]
    assert {k: (c["dtype"], c["modified"]) for k, c in section["columns"].items()} == {
        "x": ("float", False),
        "pct": ("float", True),
        "s": ("str", False),
    }

    row_records = [r for r in chunked if r["type"] == "table_rows"]
    assert len(row_records) == 4
    rows = [row for r in row_records for row in r["rows"]]
    nan_row = {
        "sample": "g1_r2",
        "values": [2, None, None],
        "group": "g1",
        "display": {"pct": {"mod": None, "fmt": "nan"}},
    }
    assert rows == [
        {
            "sample": "g1",
            "values": [1, 0.5, "a"],
            "display": {"pct": {"mod": 50.0, "fmt": "50.0"}, "s": {"mod": "a", "fmt": "<b>a</b>"}},
        },
        # A sample can have more than one row. NaN is written as null, like a missing value
        nan_row,
        nan_row,
        {"sample": "s3", "values": [3.5, None, None]},
    ]

    unchunked = [r for r in read_jsonl(write_jsonl(tmp_path)) if r["type"] == "table_rows"]
    assert [r["rows"] for r in unchunked] == [rows]
    loaded = read_records(data_export.read_jsonl(write_jsonl(tmp_path, chunk_size=1)))[2][0]
    assert isinstance(loaded, ViolinPlotInputData)

    def cells(dt) -> str:
        # repr, as NaN != NaN
        return repr(
            [
                (group, row.sample, {k: (c.raw, c.mod, c.fmt) for k, c in row.data.items()})
                for group, group_rows in dt.section_by_id[SectionKey("A")].rows_by_sgroup.items()
                for row in group_rows
            ]
        )

    assert cells(loaded.dt) == cells(inputs.dt)

    monkeypatch.setattr(config, "data_json_include", ["report"])
    assert {r["type"] for r in read_jsonl(write_jsonl(tmp_path))} == {"header", "software_versions", "end"}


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
            {"s1": {1: 2.0, 2: float("nan"), 3: float("-inf")}, "s2": {1: 3.0}},
            {"id": "line", "title": "Line", "extra_series": {"name": "ref", "pairs": [[1, 5]]}},
        ),
        # Text that reads "NaN" stays text
        linegraph.plot({"s1": {"NaN": 1.0, "b": 2.0}}, {"id": "cat_line", "title": "Cats", "categories": True}),
        box.plot({"s1": [1, 2, float("nan")], "s2": [float("inf")]}, {"id": "box", "title": "Box"}),
        heatmap.plot([[1, float("nan")], [None, 2]], ["x1", "x2"], ["s1", "s2"], {"id": "heat", "title": "Heat"}),
        scatter.plot(
            {"s1": {"x": 1, "y": float("nan"), "name": "NaN"}, "s2": [{"x": 2, "y": 3}]},
            {"id": "scatter", "title": "S"},
        ),
    ]:
        mod.add_section(plot=plot)
    report.modules = [mod]

    chunked = read_jsonl(write_jsonl(tmp_path, chunk_size=1))
    plots = {r["id"]: r for r in chunked if r["type"] == "plot"}
    assert {k: (r["plot_type"], r["module"], r["pconfig"]["title"]) for k, r in plots.items()} == {
        "bar": ("bar plot", "mod", "Bar"),
        "line": ("x/y line", "mod", "Line"),
        "cat_line": ("x/y line", "mod", "Cats"),
        "box": ("box plot", "mod", "Box"),
        "heat": ("heatmap", "mod", "Heat"),
        "scatter": ("scatter plot", "mod", "S"),
    }
    assert plots["bar"]["cats"] == [{"a": {"name": "a"}, "b": {"name": "b"}}, {"c": {"name": "c"}}]
    assert plots["heat"]["xcats"] == ["x1", "x2"]
    assert plots["line"]["pconfig"]["extra_series"]["name"] == "ref"

    data = [r for r in chunked if r["type"] == "plot_data"]
    assert [{k: v for k, v in r.items() if k != "type"} for r in data if "line" not in r["id"]] == [
        {
            "id": "bar",
            "dataset": 0,
            "data": {"s1": {"a": 1, "b": "NaN"}},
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
        # Non-finite numbers are strings, missing values null
        {"id": "box", "dataset": 0, "data": {"s1": [1, 2, "NaN"]}},
        {"id": "box", "dataset": 0, "data": {"s2": ["Infinity"]}},
        {"id": "heat", "dataset": 0, "data": [[1, "NaN"]], "ycats": ["s1"]},
        {"id": "heat", "dataset": 0, "data": [[None, 2]], "ycats": ["s2"]},
        {"id": "scatter", "dataset": 0, "data": {"s1": [{"x": 1, "y": "NaN", "name": "NaN"}]}},
        {"id": "scatter", "dataset": 0, "data": {"s2": [{"x": 2, "y": 3, "name": "s2"}]}},
    ]
    lines = [r["data"] for r in data if "line" in r["id"]]
    assert [[(s["name"], s["pairs"]) for s in chunk] for chunk in lines] == [
        [("s1", [[1, 2.0], [2, "NaN"], [3, "-Infinity"]])],
        [("s2", [[1, 3]])],
        [("s1", [["NaN", 1], ["b", 2]])],
    ]
    # Fields with default values are left out
    assert {k for chunk in lines for s in chunk for k in s} == {"name", "pairs"}

    loaded = {p.anchor: p for p in read_records(data_export.read_jsonl(write_jsonl(tmp_path, chunk_size=1)))[2]}
    # repr, as NaN != NaN
    assert {a: repr(p.model_dump(exclude={"creation_date"})) for a, p in loaded.items()} == {
        a: repr(p.model_dump(exclude={"creation_date"})) for a, p in report.current_plot_inputs.items()
    }
    heat = loaded[Anchor("heat")]
    assert isinstance(heat, heatmap.HeatmapNormalizedInputData)
    assert repr(heat.rows) == "[[1, nan], [None, 2]]"

    unchunked = [r for r in read_jsonl(write_jsonl(tmp_path)) if r["type"] == "plot_data"]
    assert len(unchunked) == 7
    joined: dict[tuple, dict | list] = {}
    for r in data:
        key = (r["id"], r["dataset"])
        prev = joined.get(key)
        joined[key] = (
            r["data"] if prev is None else {**prev, **r["data"]} if isinstance(prev, dict) else prev + r["data"]
        )
    assert joined == {(r["id"], r["dataset"]): r["data"] for r in unchunked}

    monkeypatch.setattr(config, "data_json_include", ["report", "tables"])
    assert not {"plot", "plot_data"} & {r["type"] for r in read_jsonl(write_jsonl(tmp_path))}


def test_jsonl_raw(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "data_json_compress", False)
    mod = BaseMultiqcModule(name="Mod", anchor=Anchor("mymod"))
    report.modules = [mod]
    mod.write_data_file({"s1": {"a": 1, "b": float("nan")}, "s2": {"a": float("inf")}, "s3": {"a": 2}}, "multiqc_mymod")
    mod.write_data_file({"s1": {"h": [1, 2]}}, "multiqc_mymod_hist")
    mod.write_data_file([{"x": 1}, {"x": 2}, [3]], "mymod_lines", section="lines")
    mod.write_data_file([1, 2, 3], "other_thing")
    mod.write_data_file({"s4": {"a": 4}}, "multiqc_mymod")
    hidden = BaseMultiqcModule(name="Hidden", anchor=Anchor("hidden"))
    hidden.hidden = True
    report.modules.append(hidden)
    hidden.write_data_file({"s1": {"a": 1}}, "multiqc_hidden")
    shutil.copytree(report.data_tmp_dir(), tmp_path, dirs_exist_ok=True)

    raw = [r for r in read_jsonl(write_jsonl(tmp_path, chunk_size=2)) if r["type"] == "raw"]
    assert [(r["id"], r["section"], r["shape"], r["source_key"], r["data"]) for r in raw] == [
        ("mymod", "main", "sample_scalar", "multiqc_mymod", {"s1": {"a": 1, "b": None}, "s2": {"a": None}}),
        ("mymod", "main", "sample_scalar", "multiqc_mymod", {"s3": {"a": 2}}),
        ("mymod", "hist", "sample_nested", "multiqc_mymod_hist", {"s1": {"h": [1, 2]}}),
        ("mymod", "lines", "rows", "mymod_lines", [{"x": 1}, {"x": 2}]),
        ("mymod", "lines", "rows", "mymod_lines", [[3]]),
        ("mymod", "other_thing", "other", "other_thing", [1, 2, 3]),
        ("mymod", "main_1", "sample_scalar", "multiqc_mymod_1", {"s4": {"a": 4}}),
    ]

    monkeypatch.setattr(config, "data_json_include", ["report", "tables", "plots"])
    records = read_jsonl(write_jsonl(tmp_path))
    assert records[0]["includes"] == ["report", "tables", "plots"]
    assert "raw" not in {r["type"] for r in records}
    monkeypatch.setattr(config, "data_json_include", ["report", "tables", "plots", "raw"])
    monkeypatch.setattr(config, "data_dump_file_write_raw", False)
    assert "raw" not in {r["type"] for r in read_jsonl(write_jsonl(tmp_path))}


def test_jsonl_raw_matches_v1(data_dir, tmp_path):
    modules = data_dir / "modules"
    multiqc.run(
        modules / "fastp", modules / "samtools/stats", modules / "rseqc", cfg=ClConfig(output_dir=tmp_path, strict=True)
    )
    out = tmp_path / "multiqc_data"
    v1 = json.loads((out / "multiqc_data.json").read_text())["report_saved_raw_data"]
    raw: dict[str, Any] = {}
    for r in read_jsonl(out / "multiqc.jsonl.gz"):
        if r["type"] == "raw":
            raw.setdefault(r["source_key"], {}).update(r["data"])
    # Tables saved to a file are in tables
    assert {k: v for k, v in v1.items() if k != "multiqc_general_stats"} == raw
    assert [p.name for p in out.glob("*.json")] == ["multiqc_data.json"]


def test_jsonl_data_sources_follow_the_module_that_added_them(tmp_path):
    trimmed = BaseMultiqcModule(name="FastQC (trimmed)", anchor=Anchor("fastqc_trimmed"))
    raw = BaseMultiqcModule(name="FastQC", anchor=Anchor("fastqc"))
    trimmed.add_data_source(s_name="s1", path="/trimmed/s1.zip")
    raw.add_data_source(s_name="s2", path="/raw/s2.zip")
    raw.add_data_source(s_name="s3", path="/raw/s3.txt", module="fastqc_extra")
    trimmed.name = "Falco"
    report.modules = [trimmed, raw]
    records = [r for r in data_export.iter_records() if isinstance(r, data_export.DataSourcesRecord)]
    assert [(r.id, r.label, r.sources) for r in records] == [
        ("fastqc_trimmed", "FastQC (trimmed)", {"all_sections": {"s1": "/trimmed/s1.zip"}}),
        ("fastqc", "fastqc_extra", {"all_sections": {"s2": "/raw/s2.zip", "s3": "/raw/s3.txt"}}),
    ]
    metadata = read_records(data_export.read_jsonl(write_jsonl(tmp_path)))[1]
    assert metadata["data_sources"] == {k: {s: dict(v) for s, v in d.items()} for k, d in report.data_sources.items()}
    assert metadata["data_source_labels"] == report.data_source_labels

    report.data_source_labels["fastqc"] = "FastQC"
    records = [r for r in data_export.iter_records() if isinstance(r, data_export.DataSourcesRecord)]
    assert [(r.id, r.label) for r in records] == [("fastqc_trimmed", "FastQC (trimmed)"), ("fastqc", None)]


def test_jsonl_schema_is_up_to_date():
    schema_file = Path(data_export.__file__).parent.parent / "schemas" / "multiqc-json-v2.json"
    assert json.loads(schema_file.read_text()) == data_export.json_schema(), (
        "Run scripts/generate_data_export_schema.py"
    )


def _custom_content(path: Path, samples: list[str]) -> Path:
    """One custom content file per plot type, plus general stats"""
    path.mkdir()
    values = {s: i for i, s in enumerate(samples, 1)}
    by_type = {
        "bargraph": {s: {"x": v, **({"y": v + 1} if v > 1 else {})} for s, v in values.items()},
        "linegraph": {s: {1: v, 2: v * 2.5} for s, v in values.items()},
        "box": {s: [v, v + 1, v + 2.5] for s, v in values.items()},
        "heatmap": {s: {"h1": v, "h2": v + 0.5} for s, v in values.items()},
        "scatter": {s: {"x": v, "y": v * 1.5} for s, v in values.items()},
        "violin": {s: {"m": v, "n": v + 0.5} for s, v in values.items()},
        "table": {s: {"t": v} for s, v in values.items()},
        "generalstats": {s: {"cc_metric": v} for s, v in values.items()},
    }
    for plot_type, data in by_type.items():
        (path / f"{plot_type}_mqc.yaml").write_text(
            json.dumps({"id": f"my_{plot_type}", "plot_type": plot_type, "data": data})
        )
    return path


def _run(*paths: Path, out: Path, **cfg: Any) -> tuple[Path, dict[str, Any]]:
    """Run MultiQC; return the v2 file and the inputs of every plot"""
    result = multiqc.run(*paths, cfg=ClConfig(output_dir=out, strict=True, **cfg))
    assert result.sys_exit_code == 0
    # Custom content sets pconfig.save_data_file after the plot inputs are saved to parquet
    exclude: dict[str, Any] = {"creation_date": True, "pconfig": True, "dt": {"pconfig"}}
    inputs = {str(a): json.loads(p.model_dump_json(exclude=exclude)) for a, p in report.current_plot_inputs.items()}
    return out / "multiqc_data" / "multiqc.jsonl.gz", inputs


def _blocks(path: Path) -> dict[str, list[dict]]:
    by_type: dict[str, list[dict]] = {}
    for r in read_jsonl(path):
        if r["type"] in ("header", "software_versions", "end"):
            r.pop("id")
        if r["type"] == "header":
            r["run"] = {k: v for k, v in r["run"].items() if k not in ("id", "created_at", "merged_from", "command")}
        by_type.setdefault(r["type"], []).append(r)
    return by_type


def test_jsonl_rerun(data_dir, tmp_path):
    modules = data_dir / "modules"
    first, inputs = _run(
        modules / "fastp/SAMPLE.json",
        _custom_content(tmp_path / "in", ["s1", "s2"]),
        # Columns without values, a general stats section without columns, software licenses and DOIs
        modules / "happy",
        modules / "gtdbtk",
        modules / "nextclade/SAMPLE_01.csv",
        modules / "samtools/ampliconclip",
        modules / "samtools/rmdup",
        modules / "adapterremoval/single_end",
        # Infinite values next to finite ones in a column
        modules / "dragen/issue_2328_inf_values",
        modules / "dragen/pr_1880/sample_0.wgs_coverage_metrics.csv",
        modules / "qualimap/rnaseqqc/issue_3451",
        modules / "qualimap/rnaseqqc/kidney",
        out=tmp_path / "a",
    )
    run_id = report.report_uuid
    # Only the v2 file of a run is loaded when both are given
    (first.parent / "multiqc.parquet").write_text("not parquet")
    second, rerun_inputs = _run(first, first.parent / "multiqc.parquet", out=tmp_path / "b")
    assert rerun_inputs == inputs
    assert _blocks(second) == _blocks(first)
    assert {(r["id"], r["section"]) for r in _blocks(first)["raw"]} >= {("fastp", "main"), ("my_bargraph", "main")}
    assert read_jsonl(second)[0]["run"]["merged_from"] == [{"id": run_id}]

    # Chunked files read back the same
    chunked = write_jsonl(tmp_path, chunk_size=1)
    assert _run(chunked, out=tmp_path / "c")[1] == inputs


def test_jsonl_merge(tmp_path):
    run1, _ = _run(_custom_content(tmp_path / "in1", ["s1", "s2"]), out=tmp_path / "run1")
    run2, _ = _run(_custom_content(tmp_path / "in2", ["s2", "s3"]), out=tmp_path / "run2")
    ids = [read_jsonl(p)[0]["id"] for p in (run1, run2)]

    merged, inputs = _run(run1, run2, out=tmp_path / "merged")
    assert _run(run1.parent / "multiqc.parquet", run2.parent / "multiqc.parquet", out=tmp_path / "pq")[1] == inputs
    assert set(inputs) >= {
        f"my_{t}-section-plot" for t in ("bargraph", "linegraph", "box", "heatmap", "scatter", "violin", "table")
    }
    assert set(inputs["my_bargraph-section-plot"]["data"][0]) == {"s1", "s2", "s3"}
    header = read_jsonl(merged)[0]
    assert header["run"]["merged_from"] == [{"id": i} for i in ids]
    # Raw data of both runs, by sample
    bars = [r["data"] for r in read_jsonl(merged) if r["type"] == "raw" and r["id"] == "my_bargraph"]
    assert bars == [{"s1": {"x": 1}, "s2": {"x": 1}, "s3": {"x": 2, "y": 3}}]

    run3, _ = _run(_custom_content(tmp_path / "in3", ["s4"]), out=tmp_path / "run3")
    again, _ = _run(merged, run3, out=tmp_path / "again")
    assert [r["id"] for r in read_jsonl(again)[0]["run"]["merged_from"]] == [
        header["id"],
        *ids,
        read_jsonl(run3)[0]["id"],
    ]

    # A previous run plus new logs
    new_data = _custom_content(tmp_path / "in4", ["s3", "s5"])
    new, new_inputs = _run(run1, new_data, out=tmp_path / "new")
    assert new_inputs == _run(run1.parent / "multiqc.parquet", new_data, out=tmp_path / "new_pq")[1]
    bars = [r["data"] for r in read_jsonl(new) if r["type"] == "raw" and r["id"] == "my_bargraph"]
    assert bars == [{"s1": {"x": 1}, "s2": {"x": 2, "y": 3}, "s3": {"x": 1}, "s5": {"x": 2, "y": 3}}]


def test_jsonl_run_external(tmp_path):
    assert {"external_run_id", "external_run_name", "external_pipeline"} <= {p.name for p in run_cli.params}
    (tmp_path / "ext.yaml").write_text("run_external: {run_id: 123, revision: '3.14', pipeline: null}\n")
    first, _ = _run(
        _custom_content(tmp_path / "in", ["s1"]),
        out=tmp_path / "a",
        config_files=[tmp_path / "ext.yaml"],
        external_run_name="happy_turing",
    )
    external = {"run_id": "123", "run_name": "happy_turing", "revision": "3.14"}
    header = read_jsonl(first)[0]
    assert header["run"]["external"] == external

    # A re-run of one file keeps it; values given to the new run win
    assert read_jsonl(_run(first, out=tmp_path / "b")[0])[0]["run"]["external"] == external
    renamed = read_jsonl(_run(first, out=tmp_path / "c", external_run_name="other")[0])[0]
    assert renamed["run"]["external"] == {**external, "run_name": "other"}

    # A merge has only the values given to it; merged_from has those of each source run
    plain, _ = _run(_custom_content(tmp_path / "in2", ["s2"]), out=tmp_path / "d")
    merged = read_jsonl(_run(first, plain, out=tmp_path / "e", external_pipeline="nf-core/rnaseq")[0])[0]
    assert merged["run"]["external"] == {"pipeline": "nf-core/rnaseq"}
    assert merged["run"]["merged_from"] == [
        {"id": header["id"], "external": external},
        {"id": read_jsonl(plain)[0]["id"]},
    ]
    again = read_jsonl(_run(tmp_path / "e" / "multiqc_data" / "multiqc.jsonl.gz", out=tmp_path / "f")[0])[0]
    assert (
        again["run"]["merged_from"]
        == [{"id": merged["id"], "external": merged["run"]["external"]}] + merged["run"]["merged_from"]
    )

    # Also a merge when the files are loaded by separate calls
    multiqc.reset()
    multiqc.parse_logs(plain, strict=True)
    multiqc.parse_logs(first, strict=True)
    multiqc.write_report(output_dir=tmp_path / "g", force=True)
    assert "external" not in read_jsonl(tmp_path / "g" / "multiqc_data" / "multiqc.jsonl.gz")[0]["run"]

    # A parquet run counts as a loaded run too
    multiqc.reset()
    multiqc.parse_logs(plain.parent / "multiqc.parquet", strict=True)
    multiqc.parse_logs(first, strict=True)
    multiqc.write_report(output_dir=tmp_path / "h", force=True)
    assert "external" not in read_jsonl(tmp_path / "h" / "multiqc_data" / "multiqc.jsonl.gz")[0]["run"]


def test_jsonl_refuses_incomplete_files(tmp_path):
    _run(_custom_content(tmp_path / "in", ["s1"]), out=tmp_path / "run")
    with gzip.open(tmp_path / "run" / "multiqc_data" / "multiqc.jsonl.gz", "rt") as f:
        lines = f.read().splitlines()

    def check(name: str, new_lines: list[str], error: str):
        path = tmp_path / f"{name}.multiqc.jsonl"
        path.write_text("\n".join(new_lines) + "\n")
        with pytest.raises(ValueError, match=error):
            read_records(data_export.read_jsonl(path))

    check("truncated", lines[:-1], "no end record")
    check("missing", lines[:3] + lines[4:], "end record counts")
    header = json.loads(lines[0])
    header["includes"] = ["report", "tables"]
    check("no_plots", [json.dumps(header)] + lines[1:], "written without plots")


def test_jsonl_loads_one_file_per_run(tmp_path):
    first, inputs = _run(_custom_content(tmp_path / "in", ["s1", "s2"]), out=tmp_path / "a")
    files = [first, first.parent / "multiqc.jsonl", first.parent / "multiqc.parquet"]
    # Loading this would fail the strict run
    files[1].write_text("not json")
    assert _run(*files, out=tmp_path / "b")[1] == inputs

    # A v2 file that can't be used falls back to the parquet of the same run
    first.write_bytes(gzip.compress(b"not json"))
    assert _run(*files, out=tmp_path / "c")[1] == inputs


def _dump(record: data_export.Record) -> dict:
    return json.loads(record.model_dump_json(exclude_none=not isinstance(record, data_export.CustomRecord)))


def test_jsonl_plugins(tmp_path, monkeypatch):
    """A plugin's exporter, loader, hooks, record filter and own record type"""
    calls: list[str] = []
    exported: list[data_export.Record] = []

    def export_custom(records, data_dir: Path) -> Path:
        exported.extend(records)
        path = data_dir / "multiqc.custom"
        path.write_text(json.dumps([_dump(r) for r in exported]))
        return path

    class CustomLoader:
        @staticmethod
        def can_load(path: Path) -> bool:
            return path.name.endswith("multiqc.custom")

        @staticmethod
        def load(path: Path):
            return (data_export.record_adapter.validate_python(r) for r in json.loads(path.read_text()))

    def note_modules(record):
        if isinstance(record, data_export.SoftwareVersionsRecord):
            return None
        if isinstance(record, data_export.ModuleRecord):
            return [
                record.model_copy(update={"name": record.name.upper()}),
                data_export.CustomRecord(type="x-test-note", id=record.id, note="hi", empty=None),
            ]
        return record

    def before_data_export():
        calls.append("before")
        report.data_export_filters.append(note_modules)

    def after_data_export():
        calls.append(f"after {[p.name for p in report.data_export_paths]}")

    plugins = {
        "multiqc.data_exporters.v1": [SimpleNamespace(name="custom", load=lambda: export_custom)],
        "multiqc.data_loaders.v1": [SimpleNamespace(name="custom", load=lambda: CustomLoader)],
    }
    monkeypatch.setattr(data_export, "entry_points", lambda group: plugins.get(group, []))
    monkeypatch.setitem(plugin_hooks.hook_functions, "before_data_export", [before_data_export])
    monkeypatch.setitem(plugin_hooks.hook_functions, "after_data_export", [after_data_export])
    (tmp_path / "custom.yaml").write_text(
        "data_export_formats: [jsonl, custom]\nsp: {multiqc_data: [{fn: '*multiqc.custom'}]}\n"
    )
    first, _ = _run(
        _custom_content(tmp_path / "in", ["s1", "s2"]), out=tmp_path / "a", config_files=[tmp_path / "custom.yaml"]
    )

    assert calls == ["before", "after ['multiqc.jsonl.gz', 'multiqc.custom']"]
    assert report.data_export_filters == []
    records = read_jsonl(first)
    assert [_dump(r) for r in exported] == records
    assert records[-1]["records"] == len(records) - 1
    modules = [r for r in records if r["type"] == "module"]
    assert all(r["name"].isupper() for r in modules)
    assert "software_versions" not in {r["type"] for r in records}
    notes = [r for r in records if r["type"] == "x-test-note"]
    assert notes == [{"type": "x-test-note", "id": r["id"], "note": "hi", "empty": None} for r in modules]

    # Without the plugin, a merge keeps its records; the plugin's loader reads its own file the same as jsonl
    calls.clear()
    monkeypatch.setitem(plugin_hooks.hook_functions, "before_data_export", [])
    merged, inputs = _run(first, out=tmp_path / "b")
    assert [r for r in read_jsonl(merged) if r["type"].startswith("x-")] == notes

    # With the plugin, a re-run writes each record once, the new one winning
    def renote(record):
        if isinstance(record, data_export.ModuleRecord):
            return [record, data_export.CustomRecord(type="x-test-note", id=record.id, note="new")]
        return record

    monkeypatch.setitem(
        plugin_hooks.hook_functions, "before_data_export", [lambda: report.data_export_filters.append(renote)]
    )
    rerun, _ = _run(first, out=tmp_path / "e")
    renoted = [{"type": "x-test-note", "id": n["id"], "note": "new"} for n in notes]
    assert [r for r in read_jsonl(rerun) if r["type"].startswith("x-")] == renoted
    monkeypatch.setitem(plugin_hooks.hook_functions, "before_data_export", [])
    # Loading the same run twice doesn't repeat its records
    remerged, _ = _run(first, merged, out=tmp_path / "d")
    assert [r for r in read_jsonl(remerged) if r["type"].startswith("x-")] == notes
    assert (
        _run(first.parent / "multiqc.custom", out=tmp_path / "c", config_files=[tmp_path / "custom.yaml"])[1] == inputs
    )

    # An exporter that fails part way doesn't hold up the others
    def broken(records, data_dir: Path) -> None:
        next(iter(records))
        raise RuntimeError("broken")

    plugins["multiqc.data_exporters.v1"].append(SimpleNamespace(name="broken", load=lambda: broken))
    monkeypatch.setattr(config, "data_export_formats", ["broken", "jsonl"])
    monkeypatch.setattr(config, "strict", False)
    data_export.export(tmp_path)
    assert report.data_export_paths == [tmp_path / "multiqc.jsonl.gz"]

    monkeypatch.setattr(config, "data_export_formats", ["nope"])
    warnings: list[str] = []
    monkeypatch.setattr(data_export.log, "warning", warnings.append)
    data_export.export(tmp_path)
    assert warnings == ["Unknown data export format 'nope'. Available: jsonl, custom, broken"]
    monkeypatch.setattr(config, "strict", True)
    with pytest.raises(ValueError, match="Unknown data export format 'nope'"):
        data_export.export(tmp_path)
