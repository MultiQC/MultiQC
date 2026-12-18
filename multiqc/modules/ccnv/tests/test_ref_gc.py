import json
from typing import Any

import pytest

from multiqc import BaseMultiqcModule, config, report
from multiqc.modules.ccnv.ref_gc import parse_ccnv_ref_gc, parse_ref_gc_report
from multiqc.types import LoadedFileDict


def _ref_gc_payload(**overrides: Any) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "schema_version": "2.0.0",
        "bin_size": 5000,
        "contigs": 4,
        "num_bins": 12,
        "valid_bins": 11,
        "masked_bins": 1,
        "mean_gc": 0.43125,
        "contig_lengths": {
            "chr1": 20000,
            "chr2": 15000,
            "chrX": 15000,
            "chrY": 10000,
        },
        "run": {
            "tool": "ccnv",
            "version": "1.4.0",
            "core_version": "1.4.0",
            "schema_version": "2.0.0",
            "command": "ref-gc",
        },
    }
    payload.update(overrides)
    return payload


def _make_log_file(payload: str | dict[str, Any], fn: str, s_name: str = "") -> LoadedFileDict[Any]:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return {
        "fn": fn,
        "root": "/tmp",
        "sp_key": "ccnv/ref_gc",
        "s_name": s_name,
        "f": text,
    }


def _make_module(files: list[LoadedFileDict[Any]], monkeypatch: pytest.MonkeyPatch) -> BaseMultiqcModule:
    module = BaseMultiqcModule(name="ccnv", anchor="ccnv")
    cleaned: list[LoadedFileDict[Any]] = [{**f, "s_name": module.clean_s_name(f["fn"], f)} for f in files]
    monkeypatch.setattr(module, "find_log_files", lambda _sp, **_kwargs: iter(cleaned))
    return module


def test_parse_ref_gc_report_basic() -> None:
    parsed = parse_ref_gc_report(_ref_gc_payload(), "ref_gc_synthetic.ccnv.ref_gc_qc.json")
    metrics = parsed["metrics"]

    assert parsed["version"] == "1.4.0"
    assert metrics["schema_version"] == "2.0.0"
    assert metrics["bin_size"] == 5000
    assert metrics["contigs"] == 4
    assert metrics["total_length_bp"] == 60000
    assert metrics["num_bins"] == 12
    assert metrics["valid_bins"] == 11
    assert metrics["masked_bins"] == 1
    assert metrics["pct_valid_bins"] == pytest.approx(11 / 12 * 100.0)
    assert metrics["pct_masked_bins"] == pytest.approx(1 / 12 * 100.0)
    assert metrics["mean_gc"] == pytest.approx(0.43125)


def test_parse_ref_gc_zero_bins_and_null_mean_gc() -> None:
    payload = _ref_gc_payload(
        contigs=0,
        num_bins=0,
        valid_bins=0,
        masked_bins=0,
        mean_gc=None,
        contig_lengths={},
    )
    del payload["run"]

    parsed = parse_ref_gc_report(payload, "empty.ccnv.ref_gc_qc.json")
    metrics = parsed["metrics"]

    assert parsed["version"] is None
    assert metrics["total_length_bp"] == 0
    assert metrics["pct_valid_bins"] is None
    assert metrics["pct_masked_bins"] is None
    assert metrics["mean_gc"] is None


def test_parse_ref_gc_missing_or_malformed_fields_raise() -> None:
    missing = _ref_gc_payload()
    del missing["num_bins"]
    with pytest.raises(KeyError, match="missing.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(missing, "missing.ccnv.ref_gc_qc.json")

    bad_contigs = _ref_gc_payload(contig_lengths=["chr1"])
    with pytest.raises(TypeError, match="bad_contigs.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(bad_contigs, "bad_contigs.ccnv.ref_gc_qc.json")

    bad_len = _ref_gc_payload(contig_lengths={"chr1": True})
    with pytest.raises(TypeError, match="bad_len.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(bad_len, "bad_len.ccnv.ref_gc_qc.json")

    bad_mean_gc = _ref_gc_payload(mean_gc="0.45")
    with pytest.raises(TypeError, match="bad_gc.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(bad_mean_gc, "bad_gc.ccnv.ref_gc_qc.json")

    bad_num_bins = _ref_gc_payload(num_bins=True)
    with pytest.raises(TypeError, match="bad_bins.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(bad_num_bins, "bad_bins.ccnv.ref_gc_qc.json")

    bad_schema = _ref_gc_payload(schema_version=3)
    with pytest.raises(TypeError, match="bad_schema.ccnv.ref_gc_qc.json"):
        parse_ref_gc_report(bad_schema, "bad_schema.ccnv.ref_gc_qc.json")


def test_ref_gc_naming_and_fullnames(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True

    config.fn_clean_sample_names = True
    mod_clean = _make_module(
        [
            _make_log_file(_ref_gc_payload(), "hg38_5kb.ccnv.ref_gc_qc.json"),
            _make_log_file(_ref_gc_payload(), ".ccnv.ref_gc_qc.json"),
        ],
        monkeypatch,
    )
    assert parse_ccnv_ref_gc(mod_clean) == 2
    assert set(report.saved_raw_data["multiqc_ccnv_ref_gc"].keys()) == {"hg38_5kb", ".ccnv.ref_gc_qc.json"}

    report.reset()
    config.preserve_module_raw_data = True
    config.fn_clean_sample_names = False
    mod_full = _make_module(
        [_make_log_file(_ref_gc_payload(), "hg38_5kb.ccnv.ref_gc_qc.json")],
        monkeypatch,
    )
    assert parse_ccnv_ref_gc(mod_full) == 1
    assert set(report.saved_raw_data["multiqc_ccnv_ref_gc"].keys()) == {"hg38_5kb.ccnv.ref_gc_qc.json"}


def test_render_ref_gc_sections_alerts_and_export(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    normal = _ref_gc_payload()
    normal_dup = _ref_gc_payload(valid_bins=10, masked_bins=2)
    all_masked = _ref_gc_payload(valid_bins=0, masked_bins=12, mean_gc=None)
    empty = _ref_gc_payload(contigs=0, num_bins=0, valid_bins=0, masked_bins=0, mean_gc=None, contig_lengths={})

    module = _make_module(
        [
            _make_log_file(normal, "hg38_5kb.ccnv.ref_gc_qc.json"),
            _make_log_file(normal_dup, "hg38_5kb.ccnv.ref_gc_qc.json"),
            _make_log_file(all_masked, "masked_only.ccnv.ref_gc_qc.json"),
            _make_log_file(empty, "empty_track.ccnv.ref_gc_qc.json"),
        ],
        monkeypatch,
    )
    count = parse_ccnv_ref_gc(module)

    assert count == 3
    assert report.general_stats_data == {}
    assert report.software_versions["ccnv"]["ccnv"] == ["1.4.0"]

    sections_by_anchor = {str(s.anchor): s for s in module.sections}
    assert {"ccnv-ref-gc-summary", "ccnv-ref-gc-bins"}.issubset(sections_by_anchor.keys())

    summary_alerts = sections_by_anchor["ccnv-ref-gc-summary"].alerts
    assert any(
        a.level == "warning" and set(a.affected_samples) == {"empty_track", "masked_only"} for a in summary_alerts
    )

    bins_alerts = sections_by_anchor["ccnv-ref-gc-bins"].alerts
    assert any(a.level == "info" and a.affected_samples == ["empty_track"] for a in bins_alerts)

    saved = report.saved_raw_data["multiqc_ccnv_ref_gc"]
    assert saved["hg38_5kb"]["valid_bins"] == 10
    assert saved["hg38_5kb"]["masked_bins"] == 2
    for row in saved.values():
        assert all(v is not None and not isinstance(v, (list, dict)) for v in row.values())


def test_render_ref_gc_all_zero_bins_hides_plot_with_alert(monkeypatch: pytest.MonkeyPatch) -> None:
    empty = _ref_gc_payload(contigs=0, num_bins=0, valid_bins=0, masked_bins=0, mean_gc=None, contig_lengths={})
    module = _make_module([_make_log_file(empty, "empty_track.ccnv.ref_gc_qc.json")], monkeypatch)
    assert parse_ccnv_ref_gc(module) == 1

    sections_by_anchor = {str(s.anchor): s for s in module.sections}
    bins_section = sections_by_anchor["ccnv-ref-gc-bins"]
    assert bins_section.plot == ""
    assert any(a.level == "info" and a.affected_samples == ["empty_track"] for a in bins_section.alerts)


def test_ref_gc_invalid_json_and_ignore_samples(monkeypatch: pytest.MonkeyPatch) -> None:
    unreadable: LoadedFileDict[Any] = {
        "fn": "unreadable.ccnv.ref_gc_qc.json",
        "root": "/tmp",
        "sp_key": "ccnv/ref_gc",
        "s_name": "unreadable",
        "f": None,
    }
    module_bad = _make_module(
        [
            unreadable,
            _make_log_file("{invalid", "bad.ccnv.ref_gc_qc.json"),
            _make_log_file("[1]", "list.ccnv.ref_gc_qc.json"),
        ],
        monkeypatch,
    )
    assert parse_ccnv_ref_gc(module_bad) == 0

    config.sample_names_ignore = ["*"]
    module_ignored = _make_module([_make_log_file(_ref_gc_payload(), "hg38.ccnv.ref_gc_qc.json")], monkeypatch)
    assert parse_ccnv_ref_gc(module_ignored) == 0
    assert module_ignored.sections == []
