import json
import shutil

import polars as pl

import multiqc
from multiqc import report
from multiqc.base_module import BaseMultiqcModule
from multiqc.core.update_config import ClConfig

REPEATED_FASTQC = """
module_order:
  - fastqc:
      name: FastQC
      anchor: fastqc_raw
      path_filters: ["*/raw/*"]
  - fastqc:
      name: FastQC
      anchor: fastqc_trimmed
      path_filters: ["*/trimmed/*"]
"""


def _sources_file(out_dir):
    return (out_dir / "multiqc_data" / "multiqc_sources.txt").read_text()


def _json_sources(out_dir):
    return json.loads((out_dir / "multiqc_data" / "multiqc_data.json").read_text())["report_data_sources"]


def test_repeated_module_runs_keep_their_own_sources(data_dir, tmp_path):
    for folder in ["raw", "trimmed"]:
        (tmp_path / folder).mkdir()
        shutil.copy(data_dir / "modules/fastqc/fastqc_data.txt", tmp_path / folder)
    config_file = tmp_path / "config.yaml"
    config_file.write_text(REPEATED_FASTQC)

    out = tmp_path / "out"
    multiqc.run(
        tmp_path / "raw", tmp_path / "trimmed", cfg=ClConfig(output_dir=out, config_files=[config_file], strict=True)
    )

    raw, trimmed = str(tmp_path / "raw/fastqc_data.txt"), str(tmp_path / "trimmed/fastqc_data.txt")
    assert report.data_sources == {
        "fastqc_raw": {"all_sections": {"SRR1067503_1": raw}},
        "fastqc_trimmed": {"all_sections": {"SRR1067503_1": trimmed}},
    }
    assert _json_sources(out) == report.data_sources
    assert f"fastqc_raw\tall_sections\tSRR1067503_1\t{raw}" in _sources_file(out)
    assert f"fastqc_trimmed\tall_sections\tSRR1067503_1\t{trimmed}" in _sources_file(out)

    multiqc.reset()
    rerun = tmp_path / "rerun"
    multiqc.run(out / "multiqc_data" / "multiqc.parquet", cfg=ClConfig(output_dir=rerun, strict=True))
    assert _sources_file(rerun) == _sources_file(out)


def test_sources_are_listed_by_module_name_or_given_label():
    a = BaseMultiqcModule(name="Tool", anchor="tool")
    a.add_data_source(path="/a.txt", s_name="s1")
    b = BaseMultiqcModule(name="Other Tool", anchor="other")
    b.add_data_source(path="/b.txt", s_name="s1", module="other_label", section="sec")

    assert report.data_sources == {"tool": {"all_sections": {"s1": "/a.txt"}}, "other": {"sec": {"s1": "/b.txt"}}}
    assert report.data_sources_by_label() == {
        "Tool": {"all_sections": {"s1": "/a.txt"}},
        "other_label": {"sec": {"s1": "/b.txt"}},
    }


def test_rerun_parquet_with_sources_keyed_by_module_name(data_dir, tmp_path):
    """Files written before data sources were keyed by anchor still load."""
    out = tmp_path / "out"
    multiqc.run(data_dir / "modules/fastqc/fastqc_data.txt", cfg=ClConfig(output_dir=out, strict=True))
    sources = _sources_file(out)
    assert sources.splitlines()[1].startswith("FastQC\tall_sections\tSRR1067503_1\t")
    assert list(_json_sources(out)) == ["FastQC"]

    parquet = out / "multiqc_data" / "multiqc.parquet"
    df = pl.read_parquet(parquet).drop("data_source_labels")
    df = df.with_columns(
        pl.when(pl.col("anchor") == "run_metadata")
        .then(pl.lit(json.dumps(_json_sources(out))))
        .otherwise(pl.col("data_sources"))
        .alias("data_sources")
    )
    df.write_parquet(parquet)

    multiqc.reset()
    rerun = tmp_path / "rerun"
    multiqc.run(parquet, cfg=ClConfig(output_dir=rerun, strict=True))
    assert list(report.data_sources) == ["fastqc"]
    assert _sources_file(rerun) == sources
