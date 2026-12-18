import json
import logging
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from multiqc import config, report, reset
from multiqc.modules.ccnv import MultiqcModule
from multiqc.modules.ccnv.extract import parse_extract_report
from multiqc.modules.ccnv.predict import parse_predict_report
from multiqc.modules.ccnv.ref_gc import parse_ref_gc_report
from multiqc.modules.ccnv.reference import parse_reference_report
from multiqc.utils import testing

EXTRACT = "extract/extract_single_end.ccnv.extract_qc.json"
PREDICT = "predict/predict_germline_cohort.ccnv.predict_qc.json"
REFERENCE = "reference/reference_germline_cohort.ccnv.reference_qc.json"
REF_GC = "ref_gc/ref_gc_synthetic.ccnv.ref_gc_qc.json"


@pytest.fixture(autouse=True)
def reset_multiqc() -> Iterator[None]:
    reset()
    config.preserve_module_raw_data = True
    yield
    reset()


def load(rel: str) -> dict[str, Any]:
    return json.loads((testing.data_dir() / "modules/ccnv" / rel).read_text())


def write(path: Path, raw: dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(raw))
    return path


def run(*paths: Path) -> MultiqcModule:
    report.analysis_files = list(paths)
    report.search_files(["ccnv"])
    return MultiqcModule()


def test_each_file_type_is_parsed_by_its_own_stage() -> None:
    run(testing.data_dir() / "modules/ccnv")
    raw = report.saved_raw_data
    assert sorted(raw["multiqc_ccnv_extract"]) == ["extract_paired_end", "extract_single_end"]
    assert sorted(raw["multiqc_ccnv_predict"]) == [
        "predict_germline_cohort",
        "predict_germline_fasta",
        "predict_prenatal_singleton",
        "predict_prenatal_twin",
    ]
    assert sorted(raw["multiqc_ccnv_ref_gc"]) == ["ref_gc_synthetic"]
    assert sorted(raw["multiqc_ccnv_reference"]) == [
        "ref_qc_germline_cohort",
        "reference_germline_cohort",
        "reference_germline_fasta",
        "reference_prenatal_cohort",
    ]


@pytest.mark.parametrize(
    "parse, rel, key",
    [
        (parse_extract_report, EXTRACT, "read_metrics"),
        (parse_predict_report, PREDICT, "cnv_summary"),
        (parse_reference_report, REFERENCE, "branches"),
        (parse_ref_gc_report, REF_GC, "valid_bins"),
    ],
)
def test_missing_required_field_raises_with_filename(parse, rel: str, key: str) -> None:
    raw = load(rel)
    del raw[key]
    with pytest.raises(KeyError, match="broken.json"):
        parse(raw, "broken.json")


def test_wrong_type_raises_with_filename() -> None:
    raw = load(EXTRACT)
    raw["read_metrics"] = None
    with pytest.raises(TypeError, match="broken.json"):
        parse_extract_report(raw, "broken.json")


def test_unknown_schema_major_version_warns(caplog: pytest.LogCaptureFixture) -> None:
    raw = load(EXTRACT)
    raw["schema_version"] = "9.0.0"
    with caplog.at_level(logging.WARNING):
        parse_extract_report(raw, "future.json")
    assert any("9.0.0" in r.message and "future.json" in r.message for r in caplog.records)


def test_zero_read_counts_give_missing_percentages() -> None:
    raw = load(EXTRACT)
    raw["read_metrics"] = dict.fromkeys(raw["read_metrics"], 0)
    metrics = parse_extract_report(raw, "zero.json")["metrics"]
    assert metrics["pct_reads_kept"] is None
    assert metrics["pct_reads_filtered"] is None
    assert metrics["pct_mate_dedup"] is None


def test_all_zero_sample_keeps_sections_with_alert(tmp_path: Path) -> None:
    raw = load(EXTRACT)
    raw["sample"] = "zero"
    raw["read_metrics"] = dict.fromkeys(raw["read_metrics"], 0)
    module = run(write(tmp_path / "zero.ccnv.extract_qc.json", raw))
    sections = {str(s.anchor): s for s in module.sections}
    for anchor in ("ccnv-extract-read-disposition", "ccnv-extract-filter-drops"):
        assert sections[anchor].plot == ""
        assert sections[anchor].alerts[0].affected_samples == ["zero"]


def test_default_sample_name_falls_back_to_filename_and_duplicates_warn(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    raw = load(EXTRACT)
    raw["sample"] = "SAMPLE"
    write(tmp_path / "a" / "my_bam.ccnv.extract_qc.json", raw)
    write(tmp_path / "b" / "my_bam.ccnv.extract_qc.json", raw)
    with caplog.at_level(logging.WARNING):
        run(tmp_path)
    assert list(report.saved_raw_data["multiqc_ccnv_extract"]) == ["my_bam"]
    assert any("Duplicate extract sample name 'my_bam'" in r.message for r in caplog.records)


def test_free_text_in_descriptions_is_escaped(tmp_path: Path) -> None:
    raw = load(REFERENCE)
    raw["reference_path"] = "ref_<script>.ccnv"
    raw["cohort"]["sex_inference"]["reason"] = "<tag>&reason"
    module = run(write(tmp_path / "ref.ccnv.reference_qc.json", raw))
    description = next(s.description for s in module.sections if s.anchor == "ccnv-reference-sex-inference")
    assert "<script>" not in description
    assert "<tag>" not in description
    assert "&lt;script&gt;" in description
    assert "&lt;tag&gt;&amp;reason" in description
