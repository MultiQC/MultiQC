import json
from pathlib import Path

import polars as pl
import pytest

import multiqc
from multiqc import config, report, validation
from multiqc.base_module import BaseMultiqcModule
from multiqc.core.update_config import ClConfig
from multiqc.plots.seqcontent import SeqContentNormalizedInputData, convert_legacy_sections
from multiqc.types import Anchor

PLOT_ANCHOR = Anchor("fastqc_per_base_sequence_content_plot")
FASTQC_CONTAINER = "fastqc_per_base_sequence_content_plot_div"


@pytest.fixture(autouse=True)
def reset():
    yield
    report.reset()
    config.reset()
    validation.reset()


def run_report(inputs: list[Path], output: Path, strict: bool = True) -> Path:
    result = multiqc.run(
        *inputs,
        cfg=ClConfig(output_dir=output, strict=strict, no_version_check=True, no_ai=True),
    )
    assert result.sys_exit_code == 0
    return output / "multiqc_data" / "multiqc.parquet"


def fastqc_input(path: Path, sample: str, adenine: int) -> Path:
    path.mkdir()
    report_file = path / "fastqc_data.txt"
    report_file.write_text(
        "##FastQC\t0.12.1\n"
        ">>Basic Statistics\tpass\n"
        "#Measure\tValue\n"
        f"Filename\t{sample}.fastq\n"
        "File type\tConventional base calls\n"
        "Encoding\tSanger / Illumina 1.9\n"
        "Total Sequences\t4\n"
        "Sequences flagged as poor quality\t0\n"
        "Sequence length\t2\n"
        "%GC\t50\n"
        ">>END_MODULE\n"
        ">>Per base sequence content\tpass\n"
        "#Base\tG\tA\tT\tC\n"
        f"1\t25\t{adenine}\t{50 - adenine}\t25\n"
        "2\t25\t25\t25\t25\n"
        ">>END_MODULE\n"
    )
    return report_file


def legacy_html(container: str, payload: str) -> str:
    """The custom HTML that FastQC and DRAGEN-FastQC wrote before the seqcontent plot type."""
    return (
        f'<div id="{container}"><div id="plot" class="hc-plot"></div></div>'
        f'<script type="application/json" class="fastqc_seq_content">{payload}</script>'
    )


def legacy_fastqc_bins(adenine: float) -> dict:
    # FastQC keyed bins by start position and kept the original "base" label in the values
    return {
        "1": {"base": 1.0, "g": 25, "a": adenine, "t": 50 - adenine, "c": 25},
        "10": {"base": "10-14", "g": 25, "a": 25, "t": 25, "c": 25},
    }


def adenine_by_sample(inputs) -> dict[str, dict[str, float]]:
    return {s: {b.label: b.a for b in bins} for s, bins in inputs.data.items()}


def parquet_adenine_by_sample(parquet: Path) -> dict[str, dict[str, float]]:
    df = pl.read_parquet(parquet).filter((pl.col("anchor") == PLOT_ANCHOR) & pl.col("plot_input_data").is_not_null())
    # A merged report also keeps the row loaded from its input parquet, so read the merged row
    data = max((json.loads(row)["data"] for row in df["plot_input_data"]), key=len)
    return {s: {b["label"]: b["a"] for b in bins} for s, bins in data.items()}


def make_legacy_parquet(parquet: Path, output: Path, payload: str | None = None) -> Path:
    """Rewrite a current parquet so its sequence content heatmap is stored as the old custom HTML."""
    df = pl.read_parquet(parquet)
    samples = {s: legacy_fastqc_bins(bins["1"]) for s, bins in parquet_adenine_by_sample(parquet).items()}
    modules = json.loads(df.filter(pl.col("type") == "run_metadata")["modules"][0])
    for module in modules:
        for section in module["sections"]:
            if section.get("plot_anchor") == PLOT_ANCHOR:
                section["plot_anchor"] = None
                section["content"] = legacy_html(FASTQC_CONTAINER, payload or json.dumps([module["anchor"], samples]))
    df.filter(pl.col("anchor") != PLOT_ANCHOR).with_columns(
        pl.when(pl.col("type") == "run_metadata")
        .then(pl.lit(json.dumps(modules)))
        .otherwise(pl.col("modules"))
        .alias("modules")
    ).write_parquet(output)
    return output


def test_convert_legacy_fastqc_section():
    module = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    html = legacy_html(FASTQC_CONTAINER, json.dumps(["fastqc", {"s1": legacy_fastqc_bins(20)}]))
    module.add_section(name="Per Base Sequence Content", anchor="content", content=html)
    convert_legacy_sections(module)
    section = module.sections[0]
    assert section.plot_anchor == PLOT_ANCHOR
    assert section.content == ""
    inputs = report.plot_input_data[PLOT_ANCHOR]
    assert isinstance(inputs, SeqContentNormalizedInputData)
    assert adenine_by_sample(inputs) == {"s1": {"1": 20, "10-14": 25}}


def test_convert_legacy_dragen_section():
    module = BaseMultiqcModule(name="DRAGEN-FastQC", anchor="dragen-fastqc")
    # Older DRAGEN reports keyed the payload "dragen_fastqc", not the module anchor
    samples = {"s1_R1": {"7.0": {"base": 7.0, "a": 30, "c": 20, "g": 20, "t": 30}}}
    html = legacy_html("dragen_fastqc_per_base_sequence_content_plot_div", json.dumps(["dragen_fastqc", samples]))
    module.add_section(name="Per-Position Sequence Content", anchor="content", content=html)
    convert_legacy_sections(module)
    anchor = module.sections[0].plot_anchor
    assert anchor == "dragen_fastqc_per_base_sequence_content_plot"
    inputs = report.plot_input_data[anchor]
    assert adenine_by_sample(inputs) == {"s1_R1": {"7": 30}}
    assert inputs.pconfig.title == "DRAGEN-QC: Per-Position Sequence Content"


def test_convert_leaves_other_content_unchanged():
    module = BaseMultiqcModule(name="Other tool", anchor="other")
    content = '<p>fastqc_seq_content mentioned as plain text</p><script type="application/json">{}</script>'
    module.add_section(name="Other content", anchor="other_content", content=content)
    convert_legacy_sections(module)
    assert module.sections[0].content == content
    assert module.sections[0].plot_anchor is None
    assert not report.plot_input_data


def test_convert_rejects_invalid_payload():
    module = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    html = legacy_html(FASTQC_CONTAINER, '"bad"')
    module.add_section(name="Content", anchor="content", content=html)
    with pytest.raises(ValueError, match="Invalid sequence content"):
        convert_legacy_sections(module)
    assert module.sections[0].content == html


@pytest.mark.parametrize("include_raw", [False, True])
def test_legacy_parquet_restores_heatmap(tmp_path, include_raw):
    current = run_report([fastqc_input(tmp_path / "input1", "sample1", 20)], tmp_path / "run1")
    legacy = make_legacy_parquet(current, tmp_path / "legacy_multiqc.parquet")
    inputs = [legacy, fastqc_input(tmp_path / "input2", "sample2", 40)] if include_raw else [legacy]
    restored = run_report(inputs, tmp_path / "restored")
    expected = {"sample1": {"1": 20, "10-14": 25}}
    if include_raw:
        expected["sample2"] = {"1": 40, "2": 25}
    assert parquet_adenine_by_sample(restored) == expected


def test_legacy_parquet_bad_payload_keeps_module(tmp_path):
    current = run_report([fastqc_input(tmp_path / "input1", "sample1", 20)], tmp_path / "run1")
    bad = make_legacy_parquet(current, tmp_path / "bad_multiqc.parquet", payload='"bad"')
    output = tmp_path / "combined"
    run_report([bad, fastqc_input(tmp_path / "input2", "sample2", 40)], output, strict=False)
    assert parquet_adenine_by_sample(output / "multiqc_data" / "multiqc.parquet") == {"sample2": {"1": 40, "2": 25}}
