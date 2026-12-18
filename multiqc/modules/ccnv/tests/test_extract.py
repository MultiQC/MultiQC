import copy
import json
from typing import Any

import pytest

from multiqc import BaseMultiqcModule, config, report
from multiqc.modules.ccnv.extract import parse_ccnv_extract, parse_extract_report
from multiqc.types import ColumnKey, LoadedFileDict, SampleGroup, SectionKey


def _paired_end_payload(**overrides: Any) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "schema_version": "2.0.0",
        "sample": "extract_paired_end",
        "bin_size": 5000,
        "paired_end": True,
        "contigs": 4,
        "num_bins": 12,
        "read_metrics": {
            "autosomal_reads_kept": 52,
            "effective_reads_examined": 144,
            "effective_reads_kept": 72,
            "filter_duplicate": 0,
            "filter_improper_pair": 0,
            "filter_mapq": 0,
            "filter_no_start": 0,
            "filter_secondary": 0,
            "filter_supplementary": 0,
            "filter_unmapped": 0,
            "mate_dedup_skipped": 72,
            "reads_filtered": 0,
            "reads_kept": 72,
            "reads_seen": 144,
            "sex_reads_kept": 20,
        },
        "fragmentomics": {
            "paired_end": True,
            "total_paired_fragments": 52,
            "chromatosome_mode_bp": 167.004011,
            "core_shoulder_bp": 135.0,
            "sizing_shift_bp": 1.004011,
            "self_referenced_peak_ratio": 0.538462,
            "dinucleosome_fraction": 0.115385,
            "high_mw_fraction": 0.230769,
            "helical_10bp_amplitude": 0.001986,
            "motif_diversity_score": 0.825911,
            "warnings": ["WARN_HIGH_LEUKOCYTE_DNA"],
        },
        "run": {
            "tool": "ccnv",
            "version": "1.2.0",
            "core_version": "1.2.0",
            "schema_version": "2.0.0",
            "command": "extract",
            "duration_s": 0.029,
        },
    }
    payload.update(overrides)
    return payload


def _single_end_payload(**overrides: Any) -> dict[str, Any]:
    payload = _paired_end_payload(
        sample="extract_single_end",
        paired_end=False,
        read_metrics={
            "autosomal_reads_kept": 39,
            "effective_reads_examined": 53,
            "effective_reads_kept": 53,
            "filter_duplicate": 0,
            "filter_improper_pair": 0,
            "filter_mapq": 0,
            "filter_no_start": 0,
            "filter_secondary": 0,
            "filter_supplementary": 0,
            "filter_unmapped": 0,
            "mate_dedup_skipped": 0,
            "reads_filtered": 0,
            "reads_kept": 53,
            "reads_seen": 53,
            "sex_reads_kept": 14,
        },
        fragmentomics={
            "paired_end": False,
            "total_paired_fragments": 0,
            "chromatosome_mode_bp": 166.0,
            "core_shoulder_bp": 143.0,
            "sizing_shift_bp": 0.0,
            "self_referenced_peak_ratio": 0.0,
            "dinucleosome_fraction": 0.0,
            "high_mw_fraction": 0.0,
            "helical_10bp_amplitude": 0.0,
            "motif_diversity_score": 0.687688,
            "warnings": [],
        },
    )
    payload.update(overrides)
    return payload


def _make_log_file(payload: str | dict[str, Any], fn: str, s_name: str) -> LoadedFileDict[Any]:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return {
        "fn": fn,
        "root": "/tmp",
        "sp_key": "ccnv/extract",
        "s_name": s_name,
        "f": text,
    }


def _make_module(files: list[LoadedFileDict[Any]], monkeypatch: pytest.MonkeyPatch) -> BaseMultiqcModule:
    module = BaseMultiqcModule(name="ccnv", anchor="ccnv")
    cleaned: list[LoadedFileDict[Any]] = [{**f, "s_name": module.clean_s_name(f["fn"], f)} for f in files]
    monkeypatch.setattr(module, "find_log_files", lambda _sp, **_kwargs: iter(cleaned))
    return module


def test_parse_extract_paired_and_single_end() -> None:
    parsed_pe = parse_extract_report(_paired_end_payload(), "pe.ccnv.extract_qc.json")
    assert parsed_pe is not None
    assert parsed_pe["version"] == "1.2.0"
    metrics_pe = parsed_pe["metrics"]
    assert metrics_pe["paired_end"] == "Yes"
    assert metrics_pe["bin_size"] == 5000
    assert metrics_pe["contigs"] == 4
    assert metrics_pe["num_bins"] == 12
    assert metrics_pe["reads_seen"] == 144
    assert metrics_pe["reads_kept"] == 72
    assert metrics_pe["mate_dedup_skipped"] == 72
    assert metrics_pe["reads_filtered"] == 0
    assert metrics_pe["pct_reads_kept"] == pytest.approx(50.0)
    assert metrics_pe["pct_reads_filtered"] == pytest.approx(0.0)
    assert metrics_pe["pct_mate_dedup"] == pytest.approx(50.0)
    assert metrics_pe["frag_high_mw_fraction"] == pytest.approx(0.230769)
    assert metrics_pe["frag_warnings"] == "High leukocyte DNA (>5% HMW)"
    assert parsed_pe["has_fragmentomics"] is True
    assert parsed_pe["read_disposition"] == {
        "autosomal_reads_kept": 52,
        "sex_reads_kept": 20,
        "other_reads_kept": 0,
        "mate_dedup_skipped": 72,
        "reads_filtered": 0,
    }

    parsed_se = parse_extract_report(_single_end_payload(), "se.ccnv.extract_qc.json")
    assert parsed_se is not None
    assert parsed_se["metrics"]["paired_end"] == "No"
    assert parsed_se["metrics"]["pct_reads_kept"] == pytest.approx(100.0)
    assert parsed_se["metrics"]["frag_paired_end"] == "No"
    assert parsed_se["metrics"]["frag_warnings"] is None


def test_parse_extract_without_run_and_zero_denominators() -> None:
    payload = _single_end_payload(fragmentomics=None)
    del payload["run"]
    payload["read_metrics"] = {k: 0 for k in payload["read_metrics"]}

    parsed = parse_extract_report(payload, "empty_reads.ccnv.extract_qc.json")
    assert parsed is not None
    assert parsed["version"] is None
    assert parsed["has_fragmentomics"] is False
    assert parsed["metrics"]["pct_reads_kept"] is None
    assert parsed["metrics"]["pct_reads_filtered"] is None
    assert parsed["metrics"]["pct_mate_dedup"] is None


def test_parse_extract_malformed_or_missing_required_raises(caplog: pytest.LogCaptureFixture) -> None:
    with pytest.raises(KeyError, match="other.ccnv.extract_qc.json"):
        parse_extract_report({"tool": "other"}, "other.ccnv.extract_qc.json")

    bad_type = _paired_end_payload(read_metrics=None)
    with pytest.raises(TypeError, match="bad_type.ccnv.extract_qc.json"):
        parse_extract_report(bad_type, "bad_type.ccnv.extract_qc.json")

    bad_frag = _paired_end_payload(fragmentomics="invalid")
    with pytest.raises(TypeError, match="bad_frag.ccnv.extract_qc.json"):
        parse_extract_report(bad_frag, "bad_frag.ccnv.extract_qc.json")

    bad_schema = _paired_end_payload(schema_version=2)
    with pytest.raises(TypeError, match="bad_schema.ccnv.extract_qc.json"):
        parse_extract_report(bad_schema, "bad_schema.ccnv.extract_qc.json")

    with caplog.at_level("WARNING", logger="multiqc.modules.ccnv.common"):
        parsed_v3 = parse_extract_report(_paired_end_payload(schema_version="3.0.0"), "v3.ccnv.extract_qc.json")
        assert parsed_v3["metrics"]["schema_version"] == "3.0.0"
        assert not caplog.records

        parsed_v9 = parse_extract_report(_paired_end_payload(schema_version="9.0.0"), "v9.ccnv.extract_qc.json")
        assert parsed_v9["metrics"]["schema_version"] == "9.0.0"
        assert any("9.0.0" in rec.message and "v9.ccnv.extract_qc.json" in rec.message for rec in caplog.records)

    broken = _paired_end_payload()
    del broken["read_metrics"]["filter_mapq"]
    with pytest.raises(KeyError, match="broken.ccnv.extract_qc.json"):
        parse_extract_report(broken, "broken.ccnv.extract_qc.json")


def test_render_extract_cohort_alerts_and_version(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    pe = _paired_end_payload()
    se = _single_end_payload()
    filtered = _paired_end_payload(sample="filtered_sample", fragmentomics=None)
    filtered["read_metrics"]["reads_seen"] = 200
    filtered["read_metrics"]["effective_reads_examined"] = 200
    filtered["read_metrics"]["reads_filtered"] = 56
    filtered["read_metrics"]["filter_mapq"] = 40
    filtered["read_metrics"]["filter_duplicate"] = 16

    files = [
        _make_log_file(pe, "extract_paired_end.ccnv.extract_qc.json", "extract_paired_end.ccnv.extract_qc"),
        _make_log_file(se, "extract_single_end.ccnv.extract_qc.json", "extract_single_end.ccnv.extract_qc"),
        _make_log_file(filtered, "filtered.ccnv.extract_qc.json", "filtered.ccnv.extract_qc"),
    ]
    module = _make_module(files, monkeypatch)
    count = parse_ccnv_extract(module)

    assert count == 3
    assert report.software_versions["ccnv"]["ccnv"] == ["1.2.0"]

    saved = report.saved_raw_data["multiqc_ccnv_extract"]
    assert set(saved.keys()) == {"extract_paired_end", "extract_single_end", "filtered_sample"}
    for row in saved.values():
        assert all(v is not None for v in row.values())
    assert saved["filtered_sample"]["filter_drop_mapq"] == 40
    assert saved["filtered_sample"]["pct_reads_filtered"] == pytest.approx(28.0)

    gs_headers = report.general_stats_headers[SectionKey("ccnv")]
    assert all(col["namespace"] == "ccnv: extract" for col in gs_headers.values())
    assert gs_headers[ColumnKey("reads_kept")]["title"] == "Extract Kept"
    assert gs_headers[ColumnKey("reads_kept")]["hidden"] is True
    gs_rows = report.general_stats_data[SectionKey("ccnv")]
    assert gs_rows[SampleGroup("extract_paired_end")][0].data[ColumnKey("reads_kept")] == 72

    sections = {str(s.anchor): s for s in module.sections}
    assert {
        "ccnv-extract-summary",
        "ccnv-extract-read-disposition",
        "ccnv-extract-filter-drops",
        "ccnv-extract-fragmentomics",
    }.issubset(sections.keys())

    drop_alerts = sections["ccnv-extract-filter-drops"].alerts
    assert any(set(a.affected_samples) == {"extract_paired_end", "extract_single_end"} for a in drop_alerts)

    frag_alerts = sections["ccnv-extract-fragmentomics"].alerts
    assert any(a.level == "warning" and a.affected_samples == ["extract_paired_end"] for a in frag_alerts)
    assert any(a.level == "info" and a.affected_samples == ["filtered_sample"] for a in frag_alerts)


def test_render_extract_all_zero_plots_keep_sections_with_alerts(monkeypatch: pytest.MonkeyPatch) -> None:
    zero_payload = copy.deepcopy(_single_end_payload())
    zero_payload["read_metrics"] = {k: 0 for k in zero_payload["read_metrics"]}

    module = _make_module(
        [_make_log_file(zero_payload, "zero.ccnv.extract_qc.json", "zero.ccnv.extract_qc")],
        monkeypatch,
    )
    assert parse_ccnv_extract(module) == 1

    sections = {str(s.anchor): s for s in module.sections}
    for anchor in ("ccnv-extract-read-disposition", "ccnv-extract-filter-drops"):
        assert anchor in sections
        assert sections[anchor].print_section is True
        assert sections[anchor].plot_anchor is None
        assert sections[anchor].plot == ""
        assert len(sections[anchor].alerts) == 1
        assert sections[anchor].alerts[0].affected_samples == ["extract_single_end"]


def test_extract_fallback_naming_fullnames_invalid_and_ignore(
    monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    config.preserve_module_raw_data = True
    fallback = _single_end_payload(sample="SAMPLE")
    dup = _single_end_payload(sample="SAMPLE")
    dup["num_bins"] = 99

    config.fn_clean_sample_names = True
    mod_clean = _make_module(
        [
            _make_log_file(fallback, "my_bam.ccnv.extract_qc.json", ""),
            _make_log_file(dup, "my_bam.ccnv.extract_qc.json", ""),
            _make_log_file(fallback, ".ccnv.extract_qc.json", ""),
        ],
        monkeypatch,
    )
    with caplog.at_level("WARNING", logger="multiqc.modules.ccnv.extract"):
        assert parse_ccnv_extract(mod_clean) == 2
    assert any("Duplicate extract sample name 'my_bam'" in rec.message for rec in caplog.records)
    assert set(report.saved_raw_data["multiqc_ccnv_extract"].keys()) == {"my_bam", ".ccnv.extract_qc.json"}
    assert report.saved_raw_data["multiqc_ccnv_extract"]["my_bam"]["num_bins"] == 99

    report.reset()
    config.preserve_module_raw_data = True
    config.fn_clean_sample_names = False
    mod_full = _make_module(
        [_make_log_file(fallback, "my_bam.ccnv.extract_qc.json", "my_bam.ccnv.extract_qc.json")],
        monkeypatch,
    )
    assert parse_ccnv_extract(mod_full) == 1
    assert set(report.saved_raw_data["multiqc_ccnv_extract"].keys()) == {"my_bam.ccnv.extract_qc.json"}

    report.reset()
    unreadable: LoadedFileDict[Any] = {
        "fn": "unreadable.json",
        "root": "/tmp",
        "sp_key": "ccnv/extract",
        "s_name": "unreadable",
        "f": None,
    }
    mod_bad = _make_module(
        [unreadable, _make_log_file("{bad", "bad.json", "bad"), _make_log_file("[1]", "list.json", "list")],
        monkeypatch,
    )
    assert parse_ccnv_extract(mod_bad) == 0

    config.sample_names_ignore = ["*"]
    mod_ignored = _make_module(
        [_make_log_file(_paired_end_payload(), "pe.ccnv.extract_qc.json", "pe.ccnv.extract_qc")],
        monkeypatch,
    )
    assert parse_ccnv_extract(mod_ignored) == 0
    assert mod_ignored.sections == []
