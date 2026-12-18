import copy
import json
from typing import Any

import pytest

from multiqc import BaseMultiqcModule, config, report
from multiqc.modules.ccnv.predict import parse_ccnv_predict, parse_predict_report
from multiqc.types import ColumnKey, LoadedFileDict, SampleGroup, SectionKey


def _germline_payload(**overrides: Any) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "schema_version": "2.0.0",
        "mode": "germline",
        "sample": "wgs_s1",
        "sex": "female",
        "read_metrics": {
            "effective_reads_examined": 1000,
            "effective_reads_kept": 800,
            "autosomal_reads_kept": 750,
            "sex_reads_kept": 50,
            "filter_drops": {
                "unmapped": 10,
                "mapq": 40,
                "duplicate": 120,
                "secondary": 0,
                "supplementary": 0,
                "improper_pair": 30,
                "no_start": 0,
            },
            "total_bins": 1000,
            "usable_bins": 900,
            "masked_bins": 100,
            "mean_bin_count": 500.5,
            "median_bin_count": 510.0,
            "lambda_gc": 1.07,
        },
        "cnv_summary": {
            "total_segments": 324,
            "gain_calls": 6,
            "loss_calls": 36,
            "discordant_segments": 0,
        },
        "fragmentomics": {
            "paired_end": True,
            "total_paired_fragments": 400,
            "chromatosome_mode_bp": 180.0,
            "core_shoulder_bp": 150.0,
            "sizing_shift_bp": 14.0,
            "self_referenced_peak_ratio": 0.911302,
            "dinucleosome_fraction": 0.169183,
            "high_mw_fraction": 0.871863,
            "helical_10bp_amplitude": 1e-06,
            "motif_diversity_score": 0.967307,
            "warnings": ["WARN_HIGH_LEUKOCYTE_DNA"],
        },
        "prenatal": None,
        "run": {
            "tool": "ccnv",
            "version": "1.2.0",
            "core_version": "1.2.0",
            "schema_version": "2.0.0",
            "command": "predict",
        },
    }
    payload.update(overrides)
    return payload


def _prenatal_singleton_payload() -> dict[str, Any]:
    return _germline_payload(
        mode="prenatal",
        sample="prenatal_s1",
        sex="male",
        cnv_summary={
            "total_segments": 59,
            "gain_calls": 7,
            "loss_calls": 2,
            "discordant_segments": 6,
        },
        prenatal={
            "fetal_sex": "M",
            "gestation": "singleton",
            "fetal_sexes": None,
            "male_ff": None,
            "female_ff": None,
            "twin_confidence": None,
            "active_ff": 0.234458,
            "effective_ff": 0.325619,
            "active_ff_se": 0.005627,
            "active_ff_source": "FUSED",
            "ffy": 0.233249,
            "ffx": 0.232196,
            "ffa": 0.101332,
            "ff_size": 0.282015,
            "chrx_ratio": 0.773738,
            "chry_score": 0.000381,
            "yfrac_threshold": 4.3e-05,
            "sca": {
                "call": "XY",
                "is_aneuploid": False,
                "confidence": 1.0,
                "chrx_zscore": -9.970411,
                "ff_delta": -0.001052,
            },
            "twin": {
                "call": "MM",
                "fetal_sexes": ["M", "M"],
                "is_twin": False,
                "twin_probability": 0.994662,
                "confidence": 0.638929,
                "posteriors": {
                    "FF": 0.0001,
                    "FM": 0.360971,
                    "MM": 0.638929,
                },
                "male_ff": 0.234458,
                "female_ff": 0.0,
            },
            "low_ff_warning": False,
            "warnings": [],
            "origin_summary": {
                "FETAL_CONSTITUTIONAL": 2,
                "MATERNAL_MOSAIC": 2,
                "INDETERMINATE": 2,
                "MATERNAL_AND_FETAL_INHERITED": 1,
                "PLACENTAL_MOSAIC": 2,
            },
            "lod_ff_35mb": 0.029019,
            "lod_ff_3mb": 0.099118,
        },
    )


def _make_log_file(payload: str | dict[str, Any], fn: str, s_name: str) -> LoadedFileDict[Any]:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return {
        "fn": fn,
        "root": "/tmp",
        "sp_key": "ccnv/predict",
        "s_name": s_name,
        "f": text,
    }


def _make_module(files: list[LoadedFileDict[Any]], monkeypatch: pytest.MonkeyPatch) -> BaseMultiqcModule:
    module = BaseMultiqcModule(name="ccnv", anchor="ccnv")
    cleaned: list[LoadedFileDict[Any]] = [{**f, "s_name": module.clean_s_name(f["fn"], f)} for f in files]
    monkeypatch.setattr(module, "find_log_files", lambda _sp, **_kwargs: iter(cleaned))
    return module


def test_parse_germline_full() -> None:
    parsed = parse_predict_report(_germline_payload(), "wgs_s1.json")
    assert parsed is not None
    metrics = parsed["metrics"]

    assert metrics["mode"] == "germline"
    assert metrics["sex"] == "female"
    assert metrics["effective_reads_examined"] == 1000
    assert metrics["effective_reads_kept"] == 800
    assert metrics["pct_reads_kept"] == pytest.approx(80.0)
    assert metrics["pct_usable_bins"] == pytest.approx(90.0)
    assert metrics["cnv_calls"] == 42
    assert metrics["frag_high_mw_fraction"] == pytest.approx(0.871863)
    assert metrics["frag_dinucleosome_fraction"] == pytest.approx(0.169183)
    assert metrics["frag_warnings"] == "High leukocyte DNA (>5% HMW)"
    assert parsed["has_fragmentomics"] is True
    assert parsed["has_prenatal"] is False
    assert parsed["version"] == "1.2.0"

    without_run = _germline_payload()
    del without_run["run"]
    parsed_no_run = parse_predict_report(without_run, "no_run.json")
    assert parsed_no_run is not None
    assert parsed_no_run["version"] is None


def test_parse_prenatal_singleton_with_twin_block() -> None:
    parsed = parse_predict_report(_prenatal_singleton_payload(), "prenatal_s1_qc.json")
    assert parsed is not None
    metrics = parsed["metrics"]

    assert parsed["has_prenatal"] is True
    assert metrics["prenatal_fetal_sex"] == "M"
    assert metrics["prenatal_gestation"] == "singleton"
    assert metrics["prenatal_is_twin"] is False
    assert metrics["prenatal_twin_probability"] == pytest.approx(0.994662)
    assert metrics["prenatal_twin_call"] is None
    assert metrics["prenatal_twin_confidence"] is None
    assert metrics["prenatal_male_ff"] is None
    assert metrics["prenatal_female_ff"] is None
    assert metrics["prenatal_active_ff"] == pytest.approx(0.234458)
    assert metrics["prenatal_effective_ff"] == pytest.approx(0.325619)
    assert metrics["prenatal_origin_fetal_constitutional"] == 2
    assert metrics["prenatal_twin_posterior_mm"] == pytest.approx(0.638929)
    assert parsed["ff_estimators"]["ffy"] == pytest.approx(0.233249)


def test_parse_prenatal_twin_and_warnings() -> None:
    payload = _prenatal_singleton_payload()
    prenatal = payload["prenatal"]
    prenatal["gestation"] = "twin"
    prenatal["fetal_sexes"] = ["F", "M"]
    prenatal["male_ff"] = 0.08
    prenatal["female_ff"] = 0.07
    prenatal["twin_confidence"] = 0.92
    prenatal["twin"]["call"] = "FM"
    prenatal["twin"]["fetal_sexes"] = ["F", "M"]
    prenatal["twin"]["is_twin"] = True
    prenatal["sca"]["call"] = "XXY"
    prenatal["sca"]["is_aneuploid"] = True
    prenatal["low_ff_warning"] = True
    prenatal["warnings"] = [
        "fetal fraction below warning threshold (0.04)",
        "sex chromosome aneuploidy detected: XXY",
    ]

    parsed = parse_predict_report(payload, "twin_s1_qc.json")
    assert parsed is not None
    metrics = parsed["metrics"]

    assert metrics["prenatal_fetal_sex"] == "F/M"
    assert metrics["prenatal_is_twin"] is True
    assert metrics["prenatal_twin_call"] == "FM"
    assert metrics["prenatal_twin_confidence"] == pytest.approx(0.92)
    assert metrics["prenatal_male_ff"] == pytest.approx(0.08)
    assert metrics["prenatal_female_ff"] == pytest.approx(0.07)
    assert metrics["prenatal_warnings"] == (
        "fetal fraction below warning threshold (0.04); sex chromosome aneuploidy detected: XXY"
    )


def test_parse_single_end_and_null_optionals() -> None:
    se_payload = _germline_payload(sex=None)
    se_payload["read_metrics"]["lambda_gc"] = None
    se_payload["fragmentomics"]["paired_end"] = False
    se_payload["fragmentomics"]["total_paired_fragments"] = 0
    se_payload["fragmentomics"]["warnings"] = []

    parsed_se = parse_predict_report(se_payload, "se.json")
    assert parsed_se is not None
    assert parsed_se["metrics"]["sex"] is None
    assert parsed_se["metrics"]["lambda_gc"] is None
    assert parsed_se["metrics"]["frag_paired_end"] == "No"
    assert parsed_se["metrics"]["frag_warnings"] is None

    prenatal_min = _prenatal_singleton_payload()
    prenatal_min["fragmentomics"] = None
    prenatal_min["prenatal"]["ffy"] = None
    prenatal_min["prenatal"]["ff_size"] = None
    prenatal_min["prenatal"]["active_ff_se"] = None
    prenatal_min["prenatal"]["twin"] = None
    prenatal_min["prenatal"]["origin_summary"] = {}
    prenatal_min["prenatal"]["lod_ff_35mb"] = None
    prenatal_min["prenatal"]["lod_ff_3mb"] = None
    prenatal_min["prenatal"]["sca"]["ff_delta"] = None

    parsed_min = parse_predict_report(prenatal_min, "prenatal_min.json")
    assert parsed_min is not None
    assert parsed_min["has_fragmentomics"] is False
    assert parsed_min["has_prenatal"] is True
    assert parsed_min["metrics"]["prenatal_is_twin"] is False
    assert parsed_min["metrics"]["prenatal_twin_probability"] is None
    assert parsed_min["ff_estimators"]["ffy"] is None
    assert parsed_min["ff_estimators"]["ff_size"] is None
    assert parsed_min["origin_summary"] == {}


def test_parse_zero_denominators_and_null_floats() -> None:
    payload = _germline_payload()
    payload["read_metrics"]["effective_reads_examined"] = 0
    payload["read_metrics"]["effective_reads_kept"] = 0
    payload["read_metrics"]["total_bins"] = 0
    payload["read_metrics"]["usable_bins"] = 0
    payload["read_metrics"]["masked_bins"] = 0
    payload["read_metrics"]["mean_bin_count"] = None
    payload["read_metrics"]["median_bin_count"] = None
    payload["fragmentomics"]["high_mw_fraction"] = None
    payload["fragmentomics"]["dinucleosome_fraction"] = None
    payload["fragmentomics"]["chromatosome_mode_bp"] = None

    parsed = parse_predict_report(payload, "zero.json")
    assert parsed is not None
    assert parsed["metrics"]["pct_reads_kept"] is None
    assert parsed["metrics"]["pct_usable_bins"] is None
    assert parsed["metrics"]["mean_bin_count"] is None
    assert parsed["metrics"]["frag_high_mw_fraction"] is None


def test_parse_malformed_or_missing_required_raises() -> None:
    with pytest.raises(KeyError, match="other.ccnv.predict_qc.json"):
        parse_predict_report({"tool": "other", "value": 1}, "other.ccnv.predict_qc.json")

    bad_type = _germline_payload(cnv_summary=None)
    with pytest.raises(TypeError, match="bad_type.ccnv.predict_qc.json"):
        parse_predict_report(bad_type, "bad_type.ccnv.predict_qc.json")

    bad_prenatal = _germline_payload(prenatal=["not", "a", "dict"])
    with pytest.raises(TypeError, match="bad_prenatal.ccnv.predict_qc.json"):
        parse_predict_report(bad_prenatal, "bad_prenatal.ccnv.predict_qc.json")

    bad_frag = _germline_payload(fragmentomics=["not", "a", "dict"])
    with pytest.raises(TypeError, match="bad_frag.ccnv.predict_qc.json"):
        parse_predict_report(bad_frag, "bad_frag.ccnv.predict_qc.json")

    broken = _germline_payload()
    del broken["read_metrics"]["effective_reads_kept"]
    with pytest.raises(KeyError, match="broken.json"):
        parse_predict_report(broken, "broken.json")


def test_render_mixed_cohort_and_alerts(monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    zero_germline = _germline_payload(
        sample="SAMPLE",
        fragmentomics=None,
        cnv_summary={"total_segments": 10, "gain_calls": 0, "loss_calls": 0, "discordant_segments": 0},
    )
    zero_germline["read_metrics"]["filter_drops"] = {k: 0 for k in zero_germline["read_metrics"]["filter_drops"]}

    single_end_germline = _germline_payload(sample="se_sample")
    single_end_germline["fragmentomics"]["paired_end"] = False
    single_end_germline["fragmentomics"]["total_paired_fragments"] = 0
    single_end_germline["fragmentomics"]["warnings"] = []

    dup_first = _germline_payload(sample="dup_sample")
    dup_second = _germline_payload(sample="dup_sample")
    dup_second["cnv_summary"]["gain_calls"] = 12

    prenatal_alert = _prenatal_singleton_payload()
    prenatal_alert["sample"] = "patient_<img src=x>"
    prenatal_alert["prenatal"]["sca"]["is_aneuploid"] = True
    prenatal_alert["prenatal"]["sca"]["call"] = "XXY"
    prenatal_alert["prenatal"]["low_ff_warning"] = True
    prenatal_alert["prenatal"]["warnings"] = ["sex chromosome aneuploidy detected: XXY"]

    prenatal_twin = _prenatal_singleton_payload()
    prenatal_twin["sample"] = "twin_s1"
    prenatal_twin["prenatal"]["gestation"] = "twin"
    prenatal_twin["prenatal"]["fetal_sexes"] = ["F", "M"]
    prenatal_twin["prenatal"]["male_ff"] = 0.08
    prenatal_twin["prenatal"]["female_ff"] = 0.07
    prenatal_twin["prenatal"]["twin_confidence"] = 0.91
    prenatal_twin["prenatal"]["ffy"] = None
    prenatal_twin["prenatal"]["ff_size"] = None
    prenatal_twin["prenatal"]["twin"]["call"] = "FM"
    prenatal_twin["prenatal"]["twin"]["fetal_sexes"] = ["F", "M"]
    prenatal_twin["prenatal"]["twin"]["is_twin"] = True

    files = [
        _make_log_file(zero_germline, "fallback_sample.ccnv.predict_qc.json", "fallback_sample.ccnv.predict_qc"),
        _make_log_file(single_end_germline, "se_sample.json", "se_sample"),
        _make_log_file(dup_first, "dup1.json", "dup1"),
        _make_log_file(dup_second, "dup2.json", "dup2"),
        _make_log_file(prenatal_alert, "prenatal.json", "prenatal"),
        _make_log_file(prenatal_twin, "twin.json", "twin"),
    ]
    module = _make_module(files, monkeypatch)
    with caplog.at_level("WARNING", logger="multiqc.modules.ccnv.predict"):
        count = parse_ccnv_predict(module)

    assert count == 5
    assert any("Duplicate predict sample name 'dup_sample'" in rec.message for rec in caplog.records)
    assert report.software_versions["ccnv"]["ccnv"] == ["1.2.0"]
    assert set(report.saved_raw_data["multiqc_ccnv_predict"].keys()) == {
        "fallback_sample",
        "se_sample",
        "dup_sample",
        "patient_<img src=x>",
        "twin_s1",
    }
    assert report.saved_raw_data["multiqc_ccnv_predict"]["dup_sample"]["gain_calls"] == 12
    assert report.saved_raw_data["multiqc_ccnv_predict"]["patient_<img src=x>"]["prenatal_active_ff"] == pytest.approx(
        0.234458
    )
    assert report.saved_raw_data["multiqc_ccnv_predict"]["twin_s1"]["prenatal_fetal_sex"] == "F/M"
    for row in report.saved_raw_data["multiqc_ccnv_predict"].values():
        assert all(v is not None for v in row.values())

    gs_headers = report.general_stats_headers[SectionKey("ccnv")]
    assert all(col["namespace"] == "ccnv: predict" for col in gs_headers.values())

    gs_rows = report.general_stats_data[SectionKey("ccnv")]
    ff_col = ColumnKey("prenatal_active_ff")
    assert ff_col in gs_rows[SampleGroup("patient_<img src=x>")][0].data
    assert ff_col in gs_rows[SampleGroup("twin_s1")][0].data
    assert ff_col not in gs_rows[SampleGroup("se_sample")][0].data
    assert ff_col not in gs_rows[SampleGroup("dup_sample")][0].data
    assert ff_col not in gs_rows[SampleGroup("fallback_sample")][0].data

    sections_by_anchor = {str(s.anchor): s for s in module.sections}
    expected_anchors = {
        "ccnv-predict-summary",
        "ccnv-predict-filter-drops",
        "ccnv-predict-cnv-calls",
        "ccnv-predict-fragmentomics",
        "ccnv-predict-prenatal",
        "ccnv-predict-prenatal-ff",
        "ccnv-predict-prenatal-origin",
    }
    assert expected_anchors.issubset(sections_by_anchor.keys())

    drop_alerts = sections_by_anchor["ccnv-predict-filter-drops"].alerts
    assert any("fallback_sample" in a.affected_samples for a in drop_alerts)

    cnv_alerts = sections_by_anchor["ccnv-predict-cnv-calls"].alerts
    assert any("fallback_sample" in a.affected_samples for a in cnv_alerts)

    frag_alerts = sections_by_anchor["ccnv-predict-fragmentomics"].alerts
    assert any(a.level == "warning" and "patient_<img src=x>" in a.affected_samples for a in frag_alerts)
    assert any(a.level == "info" and "fallback_sample" in a.affected_samples for a in frag_alerts)

    prenatal_alerts = sections_by_anchor["ccnv-predict-prenatal"].alerts
    assert any(a.level == "danger" and "patient_<img src=x>" in a.affected_samples for a in prenatal_alerts)
    assert any(a.level == "warning" and "patient_<img src=x>" in a.affected_samples for a in prenatal_alerts)


def test_render_all_zero_plots_keep_sections_with_alerts(monkeypatch: pytest.MonkeyPatch) -> None:
    payload = copy.deepcopy(_prenatal_singleton_payload())
    payload["read_metrics"]["filter_drops"] = {k: 0 for k in payload["read_metrics"]["filter_drops"]}
    payload["cnv_summary"] = {"total_segments": 5, "gain_calls": 0, "loss_calls": 0, "discordant_segments": 0}
    payload["prenatal"]["origin_summary"] = {}
    payload["prenatal"]["active_ff"] = 0.0
    payload["prenatal"]["effective_ff"] = 0.0
    payload["prenatal"]["ffx"] = 0.0
    payload["prenatal"]["ffa"] = 0.0
    payload["prenatal"]["ffy"] = None
    payload["prenatal"]["ff_size"] = None

    module = _make_module([_make_log_file(payload, "zero_all.json", "zero_all")], monkeypatch)
    assert parse_ccnv_predict(module) == 1

    sections = {str(s.anchor): s for s in module.sections}
    for anchor in (
        "ccnv-predict-filter-drops",
        "ccnv-predict-cnv-calls",
        "ccnv-predict-prenatal-ff",
        "ccnv-predict-prenatal-origin",
    ):
        assert anchor in sections
        assert sections[anchor].print_section is True
        assert sections[anchor].plot_anchor is None
        assert sections[anchor].plot == ""
        assert len(sections[anchor].alerts) == 1
        assert sections[anchor].alerts[0].affected_samples == ["prenatal_s1"]


def test_predict_fullnames_and_unreadable_file(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True
    config.fn_clean_sample_names = False

    unreadable: LoadedFileDict[Any] = {
        "fn": "unreadable.json",
        "root": "/tmp",
        "sp_key": "ccnv/predict",
        "s_name": "unreadable.json",
        "f": None,
    }
    files = [
        unreadable,
        _make_log_file(_germline_payload(sample="SAMPLE"), "raw_sample.json", "raw_sample.json"),
        _make_log_file(_germline_payload(sample="named_sample.bam"), "named.json", "named.json"),
    ]
    module = _make_module(files, monkeypatch)
    assert parse_ccnv_predict(module) == 2
    assert set(report.saved_raw_data["multiqc_ccnv_predict"].keys()) == {"raw_sample.json", "named_sample.bam"}


def test_invalid_json_skipped_and_ignore_samples(monkeypatch: pytest.MonkeyPatch) -> None:
    files = [_make_log_file("{not valid json", "bad.json", "bad"), _make_log_file("[1, 2]", "list.json", "list")]
    module = _make_module(files, monkeypatch)
    assert parse_ccnv_predict(module) == 0

    config.sample_names_ignore = ["*"]
    module_ignored = _make_module([_make_log_file(_germline_payload(), "wgs.json", "wgs")], monkeypatch)
    assert parse_ccnv_predict(module_ignored) == 0
    assert module_ignored.sections == []
