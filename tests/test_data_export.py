import gzip
import json
from pathlib import Path

import multiqc
from multiqc import config, report
from multiqc.core import data_export
from multiqc.core.update_config import ClConfig
from multiqc.plots.table_object import InputRow
from multiqc.plots.violin import ViolinPlotInputData
from multiqc.types import ColumnKey, SampleGroup, SampleName, SectionKey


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

    multiqc.run(
        tmp_path / "run_a" / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(output_dir=tmp_path / "run_b", strict=True),
    )
    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)
    assert report.general_stats_modules == gs_modules


def test_jsonl_export(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "tbl_mqc.tsv").write_text("# plot_type: 'table'\n# id: 'my_table'\nSample\tm\nsample_a\t1\n")
    (tmp_path / "config.yaml").write_text(
        "remove_sections: [fastp_top_overrepresented_sequences]\nreport_header_info: [{Date: 2024-01-01}]\n"
    )
    out = tmp_path / "out" / "multiqc_data"
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",
        tmp_path,
        cfg=ClConfig(output_dir=tmp_path / "out", strict=True, config_files=[tmp_path / "config.yaml"]),
    )
    assert "fastp_top_overrepresented_sequences_table" in report.current_plot_inputs
    assert (out / "multiqc_data.json").exists()

    with gzip.open(out / "multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
        lines = f.read().splitlines()
    records = [data_export.record_adapter.validate_json(line) for line in lines]
    for line, record in zip(lines, records, strict=True):
        assert line.startswith(f'{{"type":"{record.type}","id":"{record.id}"')
    types = [r.type for r in records]
    assert types == sorted(types, key=["header", "module", "table", "table_rows", "end"].index)

    header, end = records[0], records[-1]
    assert isinstance(header, data_export.HeaderRecord) and isinstance(end, data_export.EndRecord)
    assert header.id == header.run.id == end.id == report.report_uuid
    assert header.run.created_at.endswith("Z")
    assert header.run.header_info == [{"Date": "2024-01-01"}]
    assert header.includes == ["report", "tables"]
    assert end.records == len(lines) - 1

    assert {r.id for r in records if isinstance(r, data_export.TableRecord)} == {
        "general_stats_table",
        "my_table-section-plot",
    }
    gs = next(r for r in records if isinstance(r, data_export.TableRecord) and r.id == "general_stats_table")
    assert {key: section.module for key, section in gs.sections.items()} == {
        "fastp": "fastp",
        "custom_content": "custom_content",
    }
    cc_rows = next(r for r in records if isinstance(r, data_export.TableRowsRecord) and r.section == "custom_content")
    assert cc_rows.rows == {"sample_a": [1]}

    # An interactive rerun with exclude_modules hides modules instead of removing them
    next(m for m in report.modules if m.anchor == "my_table").hidden = True
    assert {r.id for r in data_export.iter_records() if r.type in ("module", "table")} == {
        "fastp",
        "general_stats_table",
    }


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

    def read(path: Path) -> list[dict]:
        return [json.loads(line) for line in path.read_text().splitlines()]

    chunked = read(data_export.write_jsonl(tmp_path, chunk_size=1))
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

    unchunked = [r for r in read(data_export.write_jsonl(tmp_path)) if r["type"] == "table_rows"]
    assert len(unchunked) == 1
    assert unchunked[0]["rows"] == {k: v for r in row_records for k, v in r["rows"].items()}

    monkeypatch.setattr(config, "data_json_include", ["report"])
    assert {r["type"] for r in read(data_export.write_jsonl(tmp_path))} == {"header", "end"}


def test_jsonl_schema_is_up_to_date():
    schema_file = Path(data_export.__file__).parent.parent / "schemas" / "multiqc-json-v2.json"
    assert json.loads(schema_file.read_text()) == data_export.json_schema(), (
        "Run scripts/generate_data_export_schema.py"
    )
