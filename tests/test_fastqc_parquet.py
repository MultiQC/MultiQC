import json
from pathlib import Path

import polars as pl
import pytest
from bs4 import BeautifulSoup

import multiqc
from multiqc.base_module import BaseMultiqcModule
from multiqc.core.update_config import ClConfig
from multiqc.modules.fastqc.sequence_content import restore_sequence_content, sequence_content_html


def run_report(inputs: list[Path], output: Path) -> Path:
    result = multiqc.run(
        *inputs,
        cfg=ClConfig(output_dir=output, strict=True, no_version_check=True, no_ai=True),
    )
    assert result.sys_exit_code == 0
    return output / "multiqc_data" / "multiqc.parquet"


def fastqc_input(path: Path, sample: str, adenine: int) -> Path:
    path.mkdir()
    report = path / "fastqc_data.txt"
    report.write_text(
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
    return report


def sequence_content(output: Path) -> dict:
    html = (output / "multiqc_report.html").read_text()
    soup = BeautifulSoup(html, "html.parser")
    assert len(soup.select("#fastqc_per_base_sequence_content_plot_div")) == 1
    assert len(soup.select("#fastqc_seq_heatmap")) == 1
    payloads = soup.select("script.fastqc_seq_content")
    assert len(payloads) == 1
    assert "function fastqc_module(" in html
    assert "/* CSS for the FastQC MultiQC Module */" in html
    payload = payloads[0].string
    assert payload is not None
    anchor, samples = json.loads(payload)
    assert anchor == "fastqc"
    return samples


@pytest.mark.parametrize(("n_reports", "include_raw"), [(1, False), (2, False), (2, True)])
def test_fastqc_parquet_roundtrip(tmp_path, n_reports, include_raw):
    inputs = [fastqc_input(tmp_path / f"input{i}", f"sample{i}", 20 + i * 10) for i in range(n_reports)]
    parquets = [run_report([source], tmp_path / f"original{i}") for i, source in enumerate(inputs)]
    direct = tmp_path / "direct"
    run_report(inputs, direct)

    restored = tmp_path / "restored"
    if include_raw:
        parquets[-1] = inputs[-1]
    restored_parquet = run_report(parquets, restored)
    assert sequence_content(restored) == sequence_content(direct)
    assert set(sequence_content(restored)) == {f"sample{i}" for i in range(n_reports)}

    # A second roundtrip must not append another copy of the custom plot.
    again = tmp_path / "again"
    run_report([restored_parquet], again)
    assert sequence_content(again) == sequence_content(direct)


def test_fastqc_parquet_overlapping_samples(tmp_path):
    first = run_report([fastqc_input(tmp_path / "first", "sample", 20)], tmp_path / "run_first")
    second = run_report([fastqc_input(tmp_path / "second", "sample", 40)], tmp_path / "run_second")
    output = tmp_path / "combined"
    run_report([first, second], output)
    samples = sequence_content(output)
    assert list(samples) == ["sample"]
    assert samples["sample"]["1"]["a"] == 40


def test_replace_names_in_parquet_report(tmp_path):
    source = fastqc_input(tmp_path / "input", "sample", 20)
    with source.open("a") as f:
        f.write(">>Per sequence GC content\tpass\n#GC Content\tCount\n40\t1\n50\t3\n>>END_MODULE\n")
    parquet = run_report([source], tmp_path / "original")
    replacement = tmp_path / "replace.tsv"
    replacement.write_text("sample\trenamed\n")
    output = tmp_path / "restored"
    result = multiqc.run(
        parquet,
        cfg=ClConfig(
            output_dir=output,
            replace_names=str(replacement),
            strict=True,
            no_version_check=True,
            no_ai=True,
        ),
    )
    assert result.sys_exit_code == 0
    data_dir = output / "multiqc_data"
    df = pl.read_parquet(data_dir / "multiqc.parquet")
    assert set(df["sample"].drop_nulls()) == {"renamed"}
    assert set(sequence_content(output)) == {"renamed"}
    restored_data = json.loads((data_dir / "multiqc_data.json").read_text())
    assert restored_data["report_data_sources"]["FastQC"]["all_sections"] == {"renamed": str(source)}


def test_fastqc_legacy_parquet_assets_are_not_paths(tmp_path):
    parquet = run_report([fastqc_input(tmp_path / "input", "sample", 20)], tmp_path / "original")
    df = pl.read_parquet(parquet)
    modules = json.loads(df.filter(pl.col("type") == "run_metadata")["modules"][0])
    for module in modules:
        if module["anchor"] == "fastqc":
            # Older parquet stores only HTML, without module IDs or asset metadata.
            module.pop("id", None)
            module["js"] = {"../../untrusted.js": str(tmp_path / "untrusted.js")}
            module["css"] = {"assets/css/untrusted.css": "https://example.invalid/asset.css"}
    legacy = tmp_path / "legacy_multiqc.parquet"
    df.with_columns(
        pl.when(pl.col("type") == "run_metadata")
        .then(pl.lit(json.dumps(modules)))
        .otherwise(pl.col("modules"))
        .alias("modules")
    ).write_parquet(legacy)
    output = tmp_path / "restored"
    run_report([legacy], output)
    assert set(sequence_content(output)) == {"sample"}
    assert "untrusted.js" not in (output / "multiqc_report.html").read_text()


def test_fastqc_custom_anchor_and_escaped_sample():
    module = BaseMultiqcModule(name="Trimmed reads", anchor="trimmed")
    sample = "</script><b>marker</b>"
    content = sequence_content_html("trimmed", "trimmed_content_plot", {sample: {"1": {"a": 25}}})
    module.add_section(name="Base content", anchor="custom_content", content=content)
    restore_sequence_content(module)
    soup = BeautifulSoup(module.sections[0].content, "html.parser")
    assert soup.find("b") is None
    payload = soup.select_one("script.fastqc_seq_content")
    assert payload is not None and payload.string is not None
    assert json.loads(payload.string) == [
        "trimmed",
        {sample: {"1": {"a": 25}}},
    ]
    assert len(module.js) == len(module.css) == 1


def test_fastqc_restoration_leaves_other_content_unchanged():
    module = BaseMultiqcModule(name="Other tool", anchor="other")
    content = '<p>fastqc_seq_content mentioned as plain text</p><script type="application/json">{}</script>'
    module.add_section(name="Other content", anchor="other_content", content=content)
    restore_sequence_content(module)
    assert module.sections[0].content == content
    assert not module.js and not module.css


def test_fastqc_restoration_rejects_mismatched_payload():
    module = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    module.add_section(
        name="Base content",
        anchor="base_content",
        content=sequence_content_html("different_module", "content_plot", {"sample": {}}),
    )
    with pytest.raises(ValueError, match="Invalid FastQC sequence content"):
        restore_sequence_content(module)


def test_fastqc_restoration_leaves_dragen_fastqc_unchanged():
    module = BaseMultiqcModule(name="DRAGEN-FastQC", anchor="dragen-fastqc")
    content = (
        '<div id="dragen_fastqc_per_base_sequence_content_plot_div"></div>'
        '<script type="application/json" class="fastqc_seq_content">["dragen-fastqc", {}]</script>'
    )
    module.add_section(name="Content", anchor="dragen_content", content=content)
    restore_sequence_content(module)
    assert module.sections[0].content == content
    assert not module.js and not module.css


def test_fastqc_restoration_combines_duplicate_sections():
    module = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    module.add_section(name="A", anchor="content", content=sequence_content_html("fastqc", "plot", {"s1": {}}))
    module.add_section(name="B", anchor="other", content="<p>other</p>")
    module.add_section(name="C", anchor="content-1", content=sequence_content_html("fastqc", "plot-1", {"s2": {}}))
    restore_sequence_content(module)
    assert [s.anchor for s in module.sections] == ["content", "other"]
    payload = BeautifulSoup(module.sections[0].content, "html.parser").select_one("script.fastqc_seq_content")
    assert payload is not None and payload.string is not None
    assert set(json.loads(payload.string)[1]) == {"s1", "s2"}


def test_fastqc_merge_keeps_section_position():
    previous = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    previous.add_section(name="Quality", anchor="quality", content="<p>q</p>")
    previous.add_section(name="Content", anchor="content", content=sequence_content_html("fastqc", "plot", {"s": {}}))
    previous.add_section(name="Status", anchor="status", content="<p>s</p>")
    module = BaseMultiqcModule(name="FastQC", anchor="fastqc")
    module.add_section(name="Quality", anchor="quality", content="<p>q</p>")
    module.add_section(name="Status", anchor="status", content="<p>s</p>")
    restore_sequence_content(module, previous)
    assert [s.name for s in module.sections] == ["Quality", "Content", "Status"]


def test_fastqc_parquet_bad_payload_keeps_modules(tmp_path):
    first = run_report([fastqc_input(tmp_path / "first", "sample1", 20)], tmp_path / "run_first")
    second = run_report([fastqc_input(tmp_path / "second", "sample2", 40)], tmp_path / "run_second")
    df = pl.read_parquet(second)
    modules = json.loads(df.filter(pl.col("type") == "run_metadata")["modules"][0])
    for module in modules:
        for section in module["sections"]:
            section["content"] = section["content"].replace('["fastqc", ', '["wrong", ')
    bad = tmp_path / "bad_multiqc.parquet"
    df.with_columns(
        pl.when(pl.col("type") == "run_metadata")
        .then(pl.lit(json.dumps(modules)))
        .otherwise(pl.col("modules"))
        .alias("modules")
    ).write_parquet(bad)
    output = tmp_path / "combined"
    result = multiqc.run(first, bad, cfg=ClConfig(output_dir=output, no_version_check=True, no_ai=True))
    assert result.sys_exit_code == 0
    html = (output / "multiqc_report.html").read_text()
    assert 'id="fastqc_per_base_sequence_content_plot_div"' in html
    assert "sample1" in html
