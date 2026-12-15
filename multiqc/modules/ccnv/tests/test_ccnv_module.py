from pathlib import Path

import pytest

from multiqc import config, report
from multiqc.base_module import ModuleNoSamplesFound
from multiqc.core import file_search
from multiqc.modules.ccnv import MultiqcModule


def test_ccnv_module_discovers_all_four_stages_without_cross_matching(tmp_path: Path) -> None:
    config.preserve_module_raw_data = True
    config.strict = True

    extract_json = """{
  "schema_version": "2.0.0",
  "sample": "s_extract",
  "bin_size": 5000,
  "paired_end": true,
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
    "sex_reads_kept": 20
  },
  "fragmentomics": null,
  "run": {"tool": "ccnv", "version": "1.2.0", "command": "extract"}
}"""

    predict_json = """{
  "schema_version": "2.0.0",
  "mode": "germline",
  "sample": "s_predict",
  "sex": "female",
  "read_metrics": {
    "effective_reads_examined": 200,
    "effective_reads_kept": 100,
    "autosomal_reads_kept": 80,
    "sex_reads_kept": 20,
    "filter_drops": {
      "unmapped": 0,
      "mapq": 5,
      "duplicate": 0,
      "secondary": 0,
      "supplementary": 0,
      "improper_pair": 0,
      "no_start": 0
    },
    "total_bins": 100,
    "usable_bins": 95,
    "masked_bins": 5,
    "mean_bin_count": 50.0,
    "median_bin_count": 50.0,
    "lambda_gc": 1.02
  },
  "cnv_summary": {
    "total_segments": 4,
    "gain_calls": 1,
    "loss_calls": 0,
    "discordant_segments": 0
  },
  "fragmentomics": null,
  "prenatal": null,
  "run": {"tool": "ccnv", "version": "1.2.0", "command": "predict"}
}"""

    ref_json = """{
  "schema_version": "2.0.0",
  "overall_verdict": "PASS",
  "worst_severity": 0,
  "messages": [],
  "parameters": {
    "bin_size": 5000,
    "mode": "germline",
    "prenatal_bin_size": null,
    "pca_components": 2,
    "min_ref_bins": 150,
    "flat": false,
    "autosomal_contigs": ["chr1", "chr2"],
    "sex_contigs": ["chrX", "chrY"],
    "sex_signal_contig": "chrY",
    "sex_cutoff": 0.01,
    "sex_source": "samplesheet",
    "gc_corrected": true,
    "mappability_corrected": true,
    "fragmentomics_corrected": false,
    "min_mappability": 0.5
  },
  "cohort": {
    "sample_count": 4,
    "sample_sexes": ["female", "female", "male", "male"],
    "sex_inference": null
  },
  "branches": {
    "autosomal": {
      "n_bins": 100,
      "n_valid": 100,
      "n_masked": 0,
      "mask_pct": 0.0,
      "mean_of_means": 0.5,
      "std_of_means": 0.1,
      "n_mean_outlier": 0,
      "outlier_pct": 0.0,
      "n_low_refs": 0,
      "signal_contig_metrics": null,
      "verdict": "PASS",
      "message": ""
    }
  },
  "reference_path": "qc/ref_demo.ccnv",
  "run": {"tool": "ccnv", "version": "1.2.0", "command": "ref-qc"}
}"""

    ref_gc_json = """{
  "schema_version": "2.0.0",
  "bin_size": 5000,
  "contigs": 2,
  "num_bins": 7,
  "valid_bins": 6,
  "masked_bins": 1,
  "mean_gc": 0.42,
  "contig_lengths": {"chr1": 20000, "chr2": 15000},
  "run": {"tool": "ccnv", "version": "1.4.0", "command": "ref-gc"}
}"""

    (tmp_path / "s_extract.ccnv.extract_qc.json").write_text(extract_json, encoding="utf-8")
    (tmp_path / "s_predict.ccnv.predict_qc.json").write_text(predict_json, encoding="utf-8")
    (tmp_path / "ref_demo.ccnv.ref_qc.json").write_text(ref_json, encoding="utf-8")
    (tmp_path / "ref_build.ccnv.reference_qc.json").write_text(
        ref_json.replace("qc/ref_demo.ccnv", "qc/ref_build.ccnv"), encoding="utf-8"
    )
    (tmp_path / "gc_track.ccnv.ref_gc_qc.json").write_text(ref_gc_json, encoding="utf-8")
    (tmp_path / "unrelated.json").write_text(
        extract_json.replace('"s_extract"', '"unrelated_sample"'), encoding="utf-8"
    )

    # Also test a shared sample name appearing in both extract and predict (standard pipeline layout)
    shared_extract = extract_json.replace('"s_extract"', '"shared_sample"')
    shared_predict = predict_json.replace('"s_predict"', '"shared_sample"')
    (tmp_path / "shared_sample.ccnv.extract_qc.json").write_text(shared_extract, encoding="utf-8")
    (tmp_path / "shared_sample.ccnv.predict_qc.json").write_text(shared_predict, encoding="utf-8")

    report.analysis_files = [str(tmp_path)]
    file_search.file_search()

    mod = MultiqcModule()
    assert mod.doi == ["10.5281/zenodo.24390872"]
    assert set(report.software_versions["ccnv"]["ccnv"]) == {"1.2.0", "1.4.0"}
    assert set(report.saved_raw_data["multiqc_ccnv_extract"].keys()) == {"s_extract", "shared_sample"}
    assert set(report.saved_raw_data["multiqc_ccnv_predict"].keys()) == {"s_predict", "shared_sample"}
    assert set(report.saved_raw_data["multiqc_ccnv_reference"].keys()) == {"ref_demo", "ref_build"}
    assert set(report.saved_raw_data["multiqc_ccnv_ref_gc"].keys()) == {"gc_track"}

    gs_namespaces = {col["namespace"] for hdrs in report.general_stats_headers.values() for col in hdrs.values()}
    assert gs_namespaces == {"ccnv: extract", "ccnv: predict"}

    shared_gs_sections = [
        section_key
        for section_key, rows in report.general_stats_data.items()
        if any(str(group) == "shared_sample" for group in rows)
    ]
    assert len(shared_gs_sections) == 2
    assert "shared_sample" in report.data_sources["ccnv"]["extract"]
    assert "shared_sample" in report.data_sources["ccnv"]["predict"]


def test_ccnv_fallback_names_honour_replace_and_ai_anonymization(tmp_path: Path) -> None:
    config.preserve_module_raw_data = True
    config.sample_names_replace = {
        "patient_42": "ANON_42",
        "patient_99": "ANON_99",
        "cohort_ref": "ANON_REF",
        "genome_gc": "ANON_GC",
    }
    config.sample_names_replace_exact = True

    extract_fallback = """{
  "schema_version": "2.0.0",
  "sample": "SAMPLE",
  "bin_size": 5000,
  "paired_end": false,
  "contigs": 1,
  "num_bins": 1,
  "read_metrics": {
    "reads_seen": 10,
    "reads_kept": 10,
    "mate_dedup_skipped": 0,
    "reads_filtered": 0,
    "effective_reads_examined": 10,
    "effective_reads_kept": 10,
    "autosomal_reads_kept": 10,
    "sex_reads_kept": 0,
    "filter_unmapped": 0,
    "filter_no_start": 0,
    "filter_secondary": 0,
    "filter_supplementary": 0,
    "filter_duplicate": 0,
    "filter_improper_pair": 0,
    "filter_mapq": 0
  },
  "fragmentomics": null
}"""

    predict_fallback = """{
  "schema_version": "2.0.0",
  "mode": "germline",
  "sample": "SAMPLE",
  "sex": null,
  "read_metrics": {
    "effective_reads_examined": 10,
    "effective_reads_kept": 10,
    "autosomal_reads_kept": 10,
    "sex_reads_kept": 0,
    "filter_drops": {
      "unmapped": 0,
      "mapq": 0,
      "duplicate": 0,
      "secondary": 0,
      "supplementary": 0,
      "improper_pair": 0,
      "no_start": 0
    },
    "total_bins": 1,
    "usable_bins": 1,
    "masked_bins": 0,
    "mean_bin_count": 10.0,
    "median_bin_count": 10.0,
    "lambda_gc": 1.0
  },
  "cnv_summary": {
    "total_segments": 1,
    "gain_calls": 0,
    "loss_calls": 0,
    "discordant_segments": 0
  },
  "fragmentomics": null,
  "prenatal": null
}"""

    ref_fallback = """{
  "schema_version": "2.0.0",
  "overall_verdict": "PASS",
  "worst_severity": 0,
  "messages": [],
  "parameters": {
    "bin_size": 5000,
    "mode": "germline",
    "prenatal_bin_size": null,
    "pca_components": 0,
    "min_ref_bins": 150,
    "flat": true,
    "autosomal_contigs": ["chr1"],
    "sex_contigs": [],
    "sex_signal_contig": null,
    "sex_cutoff": null,
    "sex_source": "none",
    "gc_corrected": false,
    "mappability_corrected": false,
    "fragmentomics_corrected": false,
    "min_mappability": 0.5
  },
  "cohort": {
    "sample_count": 0,
    "sample_sexes": null,
    "sex_inference": null
  },
  "branches": {
    "autosomal": {
      "n_bins": 1,
      "n_valid": 1,
      "n_masked": 0,
      "mask_pct": 0.0,
      "mean_of_means": 0.1,
      "std_of_means": 0.0,
      "n_mean_outlier": 0,
      "outlier_pct": 0.0,
      "n_low_refs": 0,
      "signal_contig_metrics": null,
      "verdict": "PASS",
      "message": ""
    }
  }
}"""

    ref_gc_fallback = """{
  "schema_version": "2.0.0",
  "bin_size": 5000,
  "contigs": 1,
  "num_bins": 1,
  "valid_bins": 1,
  "masked_bins": 0,
  "mean_gc": 0.45,
  "contig_lengths": {"chr1": 5000}
}"""

    (tmp_path / "patient_42.ccnv.extract_qc.json").write_text(extract_fallback, encoding="utf-8")
    (tmp_path / "patient_99.ccnv.predict_qc.json").write_text(predict_fallback, encoding="utf-8")
    (tmp_path / "cohort_ref.ccnv.ref_qc.json").write_text(ref_fallback, encoding="utf-8")
    (tmp_path / "genome_gc.ccnv.ref_gc_qc.json").write_text(ref_gc_fallback, encoding="utf-8")

    report.analysis_files = [str(tmp_path)]
    file_search.file_search()

    MultiqcModule()
    assert set(report.saved_raw_data["multiqc_ccnv_extract"].keys()) == {"ANON_42"}
    assert set(report.saved_raw_data["multiqc_ccnv_predict"].keys()) == {"ANON_99"}
    assert set(report.saved_raw_data["multiqc_ccnv_reference"].keys()) == {"ANON_REF"}
    assert set(report.saved_raw_data["multiqc_ccnv_ref_gc"].keys()) == {"ANON_GC"}
    recorded_names = {str(n) for n in report.sample_names}
    assert {"ANON_42", "ANON_99", "ANON_REF", "ANON_GC"}.issubset(recorded_names)


def test_ccnv_module_raises_no_samples_when_empty(tmp_path: Path) -> None:
    report.analysis_files = [str(tmp_path)]
    file_search.file_search()

    with pytest.raises(ModuleNoSamplesFound):
        MultiqcModule()
