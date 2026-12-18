import copy
import json
from typing import Any

import pytest

from multiqc import BaseMultiqcModule, config, report
from multiqc.modules.ccnv.reference import parse_ccnv_reference, parse_reference_report
from multiqc.types import LoadedFileDict


def _flat_ref_payload(**overrides: Any) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "schema_version": "2.0.0",
        "overall_verdict": "WARN",
        "worst_severity": 1,
        "messages": [
            "[autosomal] n_refs<150 in 2498 bins (10.45%)",
            "flat FASTA reference lacks empirical cohort noise models and sex branches",
        ],
        "parameters": {
            "bin_size": 100000,
            "mode": "germline",
            "prenatal_bin_size": None,
            "pca_components": 0,
            "min_ref_bins": 150,
            "flat": True,
            "autosomal_contigs": ["chr1", "chr2", "chrX"],
            "sex_contigs": [],
            "sex_signal_contig": "chrY",
            "sex_cutoff": None,
            "sex_source": "none",
            "gc_corrected": True,
            "mappability_corrected": True,
            "fragmentomics_corrected": False,
            "min_mappability": 0.5,
        },
        "cohort": {
            "sample_count": 0,
            "sample_sexes": None,
            "sex_inference": None,
        },
        "branches": {
            "autosomal": {
                "n_bins": 26853,
                "n_valid": 23906,
                "n_masked": 2947,
                "mask_pct": 10.974565,
                "mean_of_means": 0.097147,
                "std_of_means": 0.095074,
                "n_mean_outlier": 484,
                "outlier_pct": 2.024596,
                "n_low_refs": 2498,
                "signal_contig_metrics": None,
                "verdict": "WARN",
                "message": "n_refs<150 in 2498 bins (10.45%)",
            }
        },
        "reference_path": "flat_equCab.ccnv",
        "run": {
            "tool": "ccnv",
            "version": "1.2.0",
            "core_version": "1.2.0",
            "schema_version": "2.0.0",
            "command": "reference",
        },
    }
    payload.update(overrides)
    return payload


def _germline_cohort_payload() -> dict[str, Any]:
    return {
        "overall_verdict": "FAIL",
        "worst_severity": 2,
        "messages": [
            "[autosomal] n_refs<150 in 1506 bins (0.58%)",
            "[male_sex] usable chrY bins = 18.3% (<20%)",
        ],
        "parameters": {
            "bin_size": 10000,
            "mode": "germline",
            "prenatal_bin_size": None,
            "pca_components": 4,
            "min_ref_bins": 150,
            "flat": False,
            "autosomal_contigs": [f"chr{i}" for i in range(1, 23)],
            "sex_contigs": ["chrX", "chrY"],
            "sex_signal_contig": "chrY",
            "sex_cutoff": 0.001247,
            "sex_source": "inferred",
            "gc_corrected": True,
            "mappability_corrected": True,
            "fragmentomics_corrected": True,
            "min_mappability": 0.5,
        },
        "cohort": {
            "sample_count": 4,
            "sample_sexes": ["male", "female", "female", "male"],
            "sex_inference": {
                "cutoff": 0.001247,
                "fractions": [0.002389, 0.00014, 0.000148, 0.002412],
                "passed": True,
                "quarantined_indices": [46],
                "reason": "separated_2d",
            },
        },
        "branches": {
            "autosomal": {
                "n_bins": 287509,
                "n_valid": 261050,
                "n_masked": 26459,
                "mask_pct": 9.202842,
                "mean_of_means": 0.69927,
                "std_of_means": 0.277375,
                "n_mean_outlier": 2952,
                "outlier_pct": 1.130818,
                "n_low_refs": 1506,
                "signal_contig_metrics": None,
                "verdict": "WARN",
                "message": "n_refs<150 in 1506 bins (0.58%)",
            },
            "female_sex": {
                "n_bins": 15605,
                "n_valid": 14645,
                "n_masked": 960,
                "mask_pct": 6.151874,
                "mean_of_means": 0.703922,
                "std_of_means": 0.345398,
                "n_mean_outlier": 189,
                "outlier_pct": 1.290543,
                "n_low_refs": 701,
                "signal_contig_metrics": None,
                "verdict": "WARN",
                "message": "n_refs<150 in 701 bins (4.79%)",
            },
            "male_sex": {
                "n_bins": 21328,
                "n_valid": 16181,
                "n_masked": 5147,
                "mask_pct": 24.132596,
                "mean_of_means": 0.730984,
                "std_of_means": 0.387873,
                "n_mean_outlier": 178,
                "outlier_pct": 1.100056,
                "n_low_refs": 15010,
                "signal_contig_metrics": {
                    "signal_contig": "chrY",
                    "n_bins": 5723,
                    "n_valid": 1536,
                    "mean_of_means": 1.022769,
                    "std_of_means": 0.882723,
                    "n_mean_outlier": 80,
                    "n_low_refs": 486,
                    "n_usable": 1050,
                    "usable_pct": 18.347021,
                },
                "verdict": "FAIL",
                "message": "usable chrY bins = 18.3% (<20%)",
            },
        },
        "reference_path": "wgs_hg38.ccnv",
    }


def _prenatal_ref_payload() -> dict[str, Any]:
    payload = copy.deepcopy(_germline_cohort_payload())
    payload["overall_verdict"] = "WARN"
    payload["worst_severity"] = 1
    payload["parameters"]["mode"] = "prenatal"
    payload["parameters"]["bin_size"] = 100000
    payload["parameters"]["prenatal_bin_size"] = 100000
    payload["parameters"]["pca_components"] = 50
    payload["parameters"]["sex_source"] = "prenatal_model"
    payload["cohort"]["sex_inference"] = {
        "cutoff": 4.3e-05,
        "fractions": [],
        "passed": True,
        "quarantined_indices": [],
        "reason": "prenatal_model",
    }
    payload["branches"]["male_sex"]["verdict"] = "WARN"
    payload["branches"]["male_sex"]["signal_contig_metrics"]["unmasked_pct"] = 27.748691
    payload["branches"]["male_sex"]["signal_contig_metrics"]["usable_pct"] = 51.572327
    payload["prenatal"] = {
        "usable_autosomal_bins": 25366,
        "informative_ffy_bins": 97,
        "yfrac_threshold": 4.3e-05,
        "female_chrx_ratio_std": 0.009343,
    }
    payload["reference_path"] = "prenatal_hg38.ccnv"
    return payload


def _make_log_file(payload: str | dict[str, Any], fn: str, s_name: str) -> LoadedFileDict[Any]:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return {
        "fn": fn,
        "root": "/tmp",
        "sp_key": "ccnv/reference",
        "s_name": s_name,
        "f": text,
    }


def _make_module(files: list[LoadedFileDict[Any]], monkeypatch: pytest.MonkeyPatch) -> BaseMultiqcModule:
    module = BaseMultiqcModule(name="ccnv", anchor="ccnv")
    cleaned: list[LoadedFileDict[Any]] = [{**f, "s_name": module.clean_s_name(f["fn"], f)} for f in files]
    monkeypatch.setattr(module, "find_log_files", lambda _sp, **_kwargs: iter(cleaned))
    return module


def test_parse_flat_reference() -> None:
    parsed = parse_reference_report(_flat_ref_payload(), "flat_equCab.ccnv.reference_qc.json")
    assert parsed is not None
    ov = parsed["overview"]

    assert parsed["version"] == "1.2.0"
    assert ov["schema_version"] == "2.0.0"
    assert ov["overall_verdict"] == "WARN"
    assert ov["flat"] == "Yes"
    assert ov["sample_count"] == 0
    assert ov["n_female"] is None
    assert ov["n_male"] is None
    assert ov["n_quarantined"] is None
    assert ov["n_autosomal_contigs"] == 3
    assert ov["n_sex_contigs"] == 0
    assert len(parsed["branches"]) == 1
    assert parsed["prenatal"] is None


def test_parse_germline_cohort_fail_without_unmasked_pct() -> None:
    parsed = parse_reference_report(_germline_cohort_payload(), "wgs_hg38_qc.json")
    assert parsed is not None
    ov = parsed["overview"]

    assert ov["overall_verdict"] == "FAIL"
    assert ov["n_female"] == 2
    assert ov["n_male"] == 2
    assert ov["n_quarantined"] == 1
    assert len(parsed["sex_fractions"]) == 4

    male_branch = parsed["branches"]["male_sex"]
    assert male_branch["signal_contig"] == "chrY"
    assert male_branch["signal_unmasked_pct"] is None
    assert male_branch["signal_usable_pct"] == pytest.approx(18.347021)


def test_parse_prenatal_reference() -> None:
    parsed = parse_reference_report(_prenatal_ref_payload(), "prenatal_hg38_qc.json")
    assert parsed is not None
    assert parsed["sex_fractions"] == []
    assert parsed["branches"]["male_sex"]["signal_unmasked_pct"] == pytest.approx(27.748691)
    assert parsed["prenatal"] == {
        "usable_autosomal_bins": 25366,
        "informative_ffy_bins": 97,
        "yfrac_threshold": 4.3e-05,
        "female_chrx_ratio_std": 0.009343,
    }


def test_parse_partial_branch_n_valid_zero_and_failed_sex_inference() -> None:
    payload = _germline_cohort_payload()
    payload["cohort"]["sex_inference"] = {
        "cutoff": None,
        "fractions": [0.0001, None, 0.0002],
        "passed": False,
        "reason": "unimodal",
    }
    payload["branches"]["autosomal"] = {
        "n_bins": 100,
        "n_valid": 0,
        "n_masked": 90,
        "mask_pct": 90.0,
        "verdict": "FAIL",
        "message": "no valid bin distances",
    }
    payload["branches"]["male_sex"]["signal_contig_metrics"] = {
        "signal_contig": "chrY",
        "n_bins": 500,
        "n_valid": 0,
        "unmasked_pct": 0.0,
        "mean_of_means": None,
        "std_of_means": None,
        "n_mean_outlier": 0,
        "n_low_refs": 0,
        "n_usable": 0,
        "usable_pct": 0.0,
    }

    parsed = parse_reference_report(payload, "partial.json")
    assert parsed["overview"]["n_quarantined"] is None
    assert parsed["sex_inference_cutoff"] is None
    assert parsed["sex_inference_passed"] is False
    assert parsed["sex_fractions"] == [0.0001, 0.0002]

    bad_frac = copy.deepcopy(payload)
    bad_frac["cohort"]["sex_inference"]["fractions"] = [0.0001, "bad"]
    with pytest.raises(TypeError, match="bad_frac.json"):
        parse_reference_report(bad_frac, "bad_frac.json")

    auto = parsed["branches"]["autosomal"]
    assert auto["mean_of_means"] is None
    assert auto["outlier_pct"] is None
    assert auto["invalid_unmasked"] == 10

    male = parsed["branches"]["male_sex"]
    assert male["signal_usable_pct"] == 0.0
    assert male["signal_unmasked_pct"] == 0.0


def test_parse_malformed_or_missing_required_raises() -> None:
    with pytest.raises(KeyError, match="bad.ccnv.reference_qc.json"):
        parse_reference_report({"read_metrics": {}, "cnv_summary": {}}, "bad.ccnv.reference_qc.json")

    bad_branches = _flat_ref_payload(branches=[])
    with pytest.raises(TypeError, match="bad_branches.ccnv.reference_qc.json"):
        parse_reference_report(bad_branches, "bad_branches.ccnv.reference_qc.json")

    bad_sex_inf = _flat_ref_payload()
    bad_sex_inf["cohort"]["sex_inference"] = "not-a-dict"
    with pytest.raises(TypeError, match="bad_sex_inf.json"):
        parse_reference_report(bad_sex_inf, "bad_sex_inf.json")

    bad_branch_entry = _flat_ref_payload(branches={"autosomal": "not-a-dict"})
    with pytest.raises(TypeError, match="bad_branch_entry.json"):
        parse_reference_report(bad_branch_entry, "bad_branch_entry.json")

    bad_sig = _germline_cohort_payload()
    bad_sig["branches"]["male_sex"]["signal_contig_metrics"] = "not-a-dict"
    with pytest.raises(TypeError, match="bad_sig.json"):
        parse_reference_report(bad_sig, "bad_sig.json")

    bad_prenatal = _flat_ref_payload(prenatal="not-a-dict")
    with pytest.raises(TypeError, match="bad_prenatal.json"):
        parse_reference_report(bad_prenatal, "bad_prenatal.json")

    broken_param = _flat_ref_payload()
    del broken_param["parameters"]["bin_size"]
    with pytest.raises(KeyError, match="broken_param.json"):
        parse_reference_report(broken_param, "broken_param.json")

    broken_branch = _flat_ref_payload()
    del broken_branch["branches"]["autosomal"]["mask_pct"]
    with pytest.raises(KeyError, match="broken_branch.json"):
        parse_reference_report(broken_branch, "broken_branch.json")


def test_reference_naming_and_fullnames(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True

    with_path = _flat_ref_payload(reference_path="dir/flat_equCab.ccnv")
    without_path = _flat_ref_payload()
    del without_path["reference_path"]

    config.fn_clean_sample_names = True
    mod_clean = _make_module(
        [
            _make_log_file(with_path, "flat_equCab.ccnv.reference_qc.json", ""),
            _make_log_file(without_path, "cohort_ref.ccnv.reference_qc.json", ""),
            _make_log_file(without_path, "audited_ref.ccnv.ref_qc.json", ""),
            _make_log_file(without_path, ".ccnv.ref_qc.json", ""),
        ],
        monkeypatch,
    )
    assert parse_ccnv_reference(mod_clean) == 4
    assert set(report.saved_raw_data["multiqc_ccnv_reference"].keys()) == {
        "flat_equCab",
        "cohort_ref",
        "audited_ref",
        ".ccnv.ref_qc.json",
    }

    report.reset()
    config.preserve_module_raw_data = True
    config.fn_clean_sample_names = False
    mod_full = _make_module(
        [
            _make_log_file(with_path, "flat_equCab.ccnv.reference_qc.json", "flat_equCab.ccnv.reference_qc.json"),
            _make_log_file(without_path, "custom_ref.ccnv.ref_qc.json", "custom_ref.ccnv.ref_qc.json"),
        ],
        monkeypatch,
    )
    assert parse_ccnv_reference(mod_full) == 2
    assert set(report.saved_raw_data["multiqc_ccnv_reference"].keys()) == {
        "flat_equCab.ccnv",
        "custom_ref.ccnv.ref_qc.json",
    }


def test_render_reference_sections_alerts_and_escaping(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    flat = _flat_ref_payload()
    germline_first = _germline_cohort_payload()
    germline_first["reference_path"] = "ref_`code`_<script>.ccnv"
    germline_first["cohort"]["sex_inference"]["reason"] = "[click](javascript:alert(1))_<tag>&reason"

    germline_dup = copy.deepcopy(germline_first)
    germline_dup["parameters"]["pca_components"] = 8

    prenatal = _prenatal_ref_payload()

    files = [
        _make_log_file(flat, "flat_equCab_qc.json", "flat_equCab_qc"),
        _make_log_file(germline_first, "wgs1_qc.json", "wgs1_qc"),
        _make_log_file(germline_dup, "wgs2_qc.json", "wgs2_qc"),
        _make_log_file(prenatal, "prenatal_hg38_qc.json", "prenatal_hg38_qc"),
    ]
    module = _make_module(files, monkeypatch)
    count = parse_ccnv_reference(module)

    assert count == 3
    assert report.general_stats_data == {}
    assert report.software_versions["ccnv"]["ccnv"] == ["1.2.0"]

    sections_by_anchor = {str(s.anchor): s for s in module.sections}
    expected_anchors = {
        "ccnv-reference-overview",
        "ccnv-reference-branches",
        "ccnv-reference-branch-bins",
        "ccnv-reference-cohort-sex",
        "ccnv-reference-sex-inference",
        "ccnv-reference-prenatal",
    }
    assert expected_anchors.issubset(sections_by_anchor.keys())

    ov_alerts = sections_by_anchor["ccnv-reference-overview"].alerts
    assert any(a.level == "danger" and "ref_`code`_<script>" in a.affected_samples for a in ov_alerts)
    assert any(a.level == "warning" and "flat_equCab" in a.affected_samples for a in ov_alerts)

    sex_inf_desc = sections_by_anchor["ccnv-reference-sex-inference"].description
    assert "<script>" not in sex_inf_desc
    assert "<a " not in sex_inf_desc
    assert "<code>code</code>" not in sex_inf_desc
    assert "&lt;script&gt;" in sex_inf_desc
    assert "&lt;tag&gt;&amp;reason" in sex_inf_desc

    saved_ov = report.saved_raw_data["multiqc_ccnv_reference"]
    assert saved_ov["ref_`code`_<script>"]["pca_components"] == 8
    for row in saved_ov.values():
        assert all(v is not None and not isinstance(v, (list, dict)) for v in row.values())

    saved_br = report.saved_raw_data["multiqc_ccnv_reference_branches"]
    assert "flat_equCab (Autosomal)" in saved_br
    assert "ref_`code`_<script> (Male Sex)" in saved_br
    for row in saved_br.values():
        assert all(v is not None and not isinstance(v, (list, dict)) for v in row.values())


def test_invalid_json_and_ignore_samples(monkeypatch: pytest.MonkeyPatch) -> None:
    unreadable: LoadedFileDict[Any] = {
        "fn": "unreadable.json",
        "root": "/tmp",
        "sp_key": "ccnv/reference",
        "s_name": "unreadable",
        "f": None,
    }
    module_bad = _make_module(
        [unreadable, _make_log_file("{invalid", "bad.json", "bad"), _make_log_file("[1]", "list.json", "list")],
        monkeypatch,
    )
    assert parse_ccnv_reference(module_bad) == 0

    config.sample_names_ignore = ["*"]
    module_ignored = _make_module([_make_log_file(_flat_ref_payload(), "flat.json", "flat")], monkeypatch)
    assert parse_ccnv_reference(module_ignored) == 0
    assert module_ignored.sections == []


def test_parse_cohort_screening_and_validation() -> None:
    payload_no_screening = _flat_ref_payload()
    parsed_none = parse_reference_report(payload_no_screening, "flat.ccnv.reference_qc.json")
    assert parsed_none["screening"] is None
    assert "screening_action" not in parsed_none["overview"]

    payload = _germline_cohort_payload()
    payload["cohort"]["screening"] = {
        "action": "exclude",
        "input_sample_count": 14,
        "retained_sample_count": 12,
        "flagged_count": 2,
        "excluded_count": 2,
        "flagged_indices": [3, 11],
        "reason_counts": {
            "autosomal_imbalance": 1,
            "high_dispersion": 1,
            "low_depth": 1,
        },
        "flagged_reasons": {"3": ["low_depth", "high_dispersion"], "11": ["autosomal_imbalance"]},
        "flagged_metrics": {},
    }
    parsed = parse_reference_report(payload, "screened.ccnv.ref_qc.json")
    screening = parsed["screening"]
    assert screening is not None
    assert screening["action"] == "exclude"
    assert screening["input_sample_count"] == 14
    assert screening["retained_sample_count"] == 12
    assert screening["flagged_count"] == 2
    assert screening["excluded_count"] == 2
    assert screening["flagged_pct"] == pytest.approx(2 / 14 * 100.0)
    assert screening["excluded_pct"] == pytest.approx(2 / 14 * 100.0)
    assert screening["reason_counts"] == {
        "autosomal_imbalance": 1,
        "high_dispersion": 1,
        "low_depth": 1,
    }
    assert screening["reasons_summary"] == "autosomal_imbalance=1, high_dispersion=1, low_depth=1"

    ov = parsed["overview"]
    assert ov["screening_action"] == "exclude"
    assert ov["screening_input_samples"] == 14
    assert ov["screening_flagged"] == 2
    assert ov["screening_excluded"] == 2
    assert ov["screening_excluded_pct"] == pytest.approx(2 / 14 * 100.0)

    empty_screening = copy.deepcopy(payload)
    empty_screening["cohort"]["screening"] = {
        "action": "exclude",
        "input_sample_count": 0,
        "retained_sample_count": 0,
        "flagged_count": 0,
        "excluded_count": 0,
        "flagged_indices": [],
        "reason_counts": {},
        "flagged_reasons": {},
        "flagged_metrics": {},
    }
    parsed_empty = parse_reference_report(empty_screening, "empty_screening.ccnv.ref_qc.json")
    assert parsed_empty["screening"]["flagged_pct"] is None
    assert parsed_empty["screening"]["excluded_pct"] is None
    assert parsed_empty["screening"]["reasons_summary"] is None

    bad_type = copy.deepcopy(payload)
    bad_type["cohort"]["screening"] = []
    with pytest.raises(TypeError, match="bad_type.json"):
        parse_reference_report(bad_type, "bad_type.json")

    missing_key = copy.deepcopy(payload)
    del missing_key["cohort"]["screening"]["reason_counts"]
    with pytest.raises(KeyError, match="missing_key.json"):
        parse_reference_report(missing_key, "missing_key.json")

    bad_count = copy.deepcopy(payload)
    bad_count["cohort"]["screening"]["flagged_count"] = True
    with pytest.raises(TypeError, match="bad_count.json"):
        parse_reference_report(bad_count, "bad_count.json")

    bad_reasons = copy.deepcopy(payload)
    bad_reasons["cohort"]["screening"]["reason_counts"] = {"low_depth": "1"}
    with pytest.raises(TypeError, match="bad_reasons.json"):
        parse_reference_report(bad_reasons, "bad_reasons.json")


def test_render_cohort_screening_sections_and_alerts(monkeypatch: pytest.MonkeyPatch) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    excluded_ref = _germline_cohort_payload()
    excluded_ref["reference_path"] = "ref_excluded.ccnv"
    excluded_ref["cohort"]["screening"] = {
        "action": "exclude",
        "input_sample_count": 14,
        "retained_sample_count": 12,
        "flagged_count": 2,
        "excluded_count": 2,
        "flagged_indices": [3, 11],
        "reason_counts": {
            "low_depth": 1,
            "autosomal_imbalance": 1,
            "custom_future_reason": 1,
        },
        "flagged_reasons": {},
        "flagged_metrics": {},
    }

    warn_ref = _germline_cohort_payload()
    warn_ref["reference_path"] = "ref_warned.ccnv"
    warn_ref["cohort"]["screening"] = {
        "action": "warn",
        "input_sample_count": 10,
        "retained_sample_count": 10,
        "flagged_count": 1,
        "excluded_count": 0,
        "flagged_indices": [2],
        "reason_counts": {"sex_anomaly": 1},
        "flagged_reasons": {},
        "flagged_metrics": {},
    }

    clean_ref = _germline_cohort_payload()
    clean_ref["reference_path"] = "ref_clean.ccnv"
    clean_ref["cohort"]["screening"] = {
        "action": "exclude",
        "input_sample_count": 12,
        "retained_sample_count": 12,
        "flagged_count": 0,
        "excluded_count": 0,
        "flagged_indices": [],
        "reason_counts": {},
        "flagged_reasons": {},
        "flagged_metrics": {},
    }

    flat_ref = _flat_ref_payload()

    module = _make_module(
        [
            _make_log_file(excluded_ref, "ref_excluded.ccnv.ref_qc.json", ""),
            _make_log_file(warn_ref, "ref_warned.ccnv.ref_qc.json", ""),
            _make_log_file(clean_ref, "ref_clean.ccnv.ref_qc.json", ""),
            _make_log_file(flat_ref, "flat.ccnv.reference_qc.json", ""),
        ],
        monkeypatch,
    )
    assert parse_ccnv_reference(module) == 4

    sections_by_anchor = {str(s.anchor): s for s in module.sections}
    assert "ccnv-reference-screening" in sections_by_anchor
    assert "ccnv-reference-screening-reasons" in sections_by_anchor

    screening_alerts = sections_by_anchor["ccnv-reference-screening"].alerts
    assert any(a.level == "warning" and a.affected_samples == ["ref_warned"] for a in screening_alerts)
    assert any(a.level == "info" and a.affected_samples == ["ref_excluded"] for a in screening_alerts)

    reason_alerts = sections_by_anchor["ccnv-reference-screening-reasons"].alerts
    assert any(a.level == "info" and a.affected_samples == ["ref_clean"] for a in reason_alerts)

    saved_ov = report.saved_raw_data["multiqc_ccnv_reference"]
    assert saved_ov["ref_excluded"]["screening_excluded"] == 2
    assert saved_ov["ref_warned"]["screening_action"] == "warn"
    assert "screening_action" not in saved_ov["flat_equCab"]
    for row in saved_ov.values():
        assert all(v is not None and not isinstance(v, (list, dict)) for v in row.values())
