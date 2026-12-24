import json
from pathlib import Path

import pytest

import multiqc
from multiqc import report
from multiqc.core.update_config import ClConfig


@pytest.mark.parametrize(
    ("pattern", "replacement", "options", "expected"),
    [
        ("smalltest", "case", {}, "case_S10"),
        ("smalltest_S10", "case", {"sample_names_replace_exact": True}, "case"),
        ("smalltest", "case", {"sample_names_replace_exact": True}, "smalltest_S10"),
        ("smalltest", "case", {"sample_names_replace_complete": True}, "case"),
        (r"smalltest_S(\d+)", r"case_\1", {"sample_names_replace_regex": True}, "case_10"),
    ],
)
def test_parquet_replace_names(
    data_dir: Path, tmp_path: Path, pattern: str, replacement: str, options: dict[str, bool], expected: str
) -> None:
    source = data_dir / "modules/fastp/SAMPLE.json"
    multiqc.run(
        source,
        data_dir / "modules/fastp/single_end/fastp.json",
        cfg=ClConfig(output_dir=tmp_path / "first", strict=True, make_report=False),
    )
    multiqc.reset()

    names = tmp_path / "names.tsv"
    names.write_text(f"{pattern}\t{replacement}\nSRR5442949_1\texcluded\n")
    out = tmp_path / "rerun"
    multiqc.run(
        tmp_path / "first/multiqc_data/multiqc.parquet",
        cfg=ClConfig(
            output_dir=out,
            strict=True,
            replace_names=str(names),
            ignore_samples=["excluded"],
            cl_config=[json.dumps(options)],
        ),
    )

    assert report.data_sources["fastp"]["all_sections"] == {expected: str(source)}
    for filename in ("multiqc_general_stats", "fastp_filtered_reads_plot", "fastp-duprates-plot"):
        rows = (out / "multiqc_data" / f"{filename}.txt").read_text().splitlines()
        assert [row.split("\t")[0] for row in rows[1:]] == [expected]
    plots = json.loads((out / "multiqc_data/multiqc_data.json").read_text())["report_plot_data"]
    assert plots["fastp_filtered_reads_plot"]["datasets"][0]["samples"] == [expected]
    assert [line["name"] for line in plots["fastp-duprates-plot"]["datasets"][0]["lines"]] == [expected]
