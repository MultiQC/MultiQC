import gzip
import json
import os
import re
from unittest import mock

import pytest

import multiqc
from multiqc import BaseMultiqcModule, report, write_report
from multiqc.core.update_config import ClConfig


@pytest.fixture()
def stub_modules():
    """
    Set stub modules to make write_report work
    """
    report.modules = [BaseMultiqcModule()]


@pytest.mark.parametrize(
    "options,expected_files",
    [
        ({}, {"multiqc_report.html", "multiqc_data"}),
        ({"filename": "NAME"}, {"NAME.html", "NAME_data"}),
        ({"filename": "NAME.html"}, {"NAME.html", "NAME_data"}),
        ({"title": "My Title"}, {"My-Title_multiqc_report.html", "My-Title_multiqc_report_data"}),
        ({"make_data_dir": False}, {"multiqc_report.html"}),
        ({"make_report": False}, {"multiqc_data"}),
        ({"make_report": False, "make_data_dir": False}, set()),
    ],
)
def test_filename(stub_modules, tmp_path, options, expected_files):
    """
    Verify that the filename option works
    """
    write_report(output_dir=tmp_path, **options)

    assert set(os.listdir(tmp_path)) == expected_files


def test_write_stdout(stub_modules, tmp_path, capsys):
    """
    Verify stdout option: stdout contains only HTML, nothing else is written to disk
    """
    files_before = set(os.listdir(tmp_path))
    os.chdir(tmp_path)

    write_report(filename="stdout")

    captured = capsys.readouterr()
    assert captured.out.startswith("""<!doctype html>\n<html lang="en">\n  <head>""")

    files_after = set(os.listdir(tmp_path))
    assert files_before == files_after


def test_zip_data_dir_with_rerun(stub_modules, tmp_path):
    """
    Verify that zip_data_dir works correctly when re-running with --force.
    This tests the fix for the bug where a file named 'multiqc_data' was created,
    causing NotADirectoryError on subsequent runs.
    See https://github.com/MultiQC/MultiQC/issues/3358
    """
    # First run with zip_data_dir
    write_report(output_dir=tmp_path, zip_data_dir=True)

    # Check that the zip file was created and the data directory was removed
    assert (tmp_path / "multiqc_data.zip").exists()
    assert not (tmp_path / "multiqc_data").exists()

    # Second run with --force should work without errors
    write_report(output_dir=tmp_path, zip_data_dir=True, force=True)

    # Check again
    assert (tmp_path / "multiqc_data.zip").exists()
    assert not (tmp_path / "multiqc_data").exists()


@pytest.mark.parametrize(
    "no_ai,ai_summary,expect_ai_data",
    [(False, False, True), (True, False, False), (True, True, True)],
)
def test_no_ai_skips_ai_report_metadata(data_dir, tmp_path, monkeypatch, no_ai, ai_summary, expect_ai_data):
    """
    Verify that the AI report metadata and pseudonym map are left out of the report when AI is disabled
    """
    monkeypatch.setenv("MQC_STUB_AI_RESPONSE", "1")
    monkeypatch.setenv("SEQERA_ACCESS_TOKEN", "test")
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json",
        cfg=ClConfig(output_dir=tmp_path, no_ai=no_ai, ai_summary=ai_summary, development=True),
    )

    html = (tmp_path / "multiqc_report.html").read_text()
    metadata = re.search(r'aiReportMetadataBase64 = "([^"]*)";', html)
    pseudonym_map = re.search(r'aiPseudonymMap = JSON\.parse\(atob\("([^"]*)"\)', html)
    assert metadata and pseudonym_map
    assert bool(metadata.group(1)) == expect_ai_data
    assert bool(pseudonym_map.group(1)) == expect_ai_data
    assert (tmp_path / "multiqc_data" / "llms-full.txt").exists() == expect_ai_data


@pytest.mark.parametrize("data_dump_file", [True, False])
@pytest.mark.parametrize("no_megaqc_upload", [None, True])
def test_megaqc_upload(data_dir, tmp_path, monkeypatch, data_dump_file, no_megaqc_upload):
    """
    Verify that the MegaQC upload does not depend on data_dump_file and is skipped with no_megaqc_upload
    """
    posted = []

    def fake_post(url, data, **kwargs):
        posted.append(json.loads(gzip.decompress(data))["data"])
        return mock.Mock(status_code=200, text='{"success": true, "message": "ok"}')

    monkeypatch.setattr("multiqc.utils.megaqc.requests.post", fake_post)
    multiqc.run(
        data_dir / "modules/kallisto",
        cfg=ClConfig(
            output_dir=tmp_path,
            no_megaqc_upload=no_megaqc_upload,
            data_format="json",
            cl_config=["megaqc_url: http://megaqc.invalid/api", f"data_dump_file: {str(data_dump_file).lower()}"],
        ),
    )

    assert len(posted) == (0 if no_megaqc_upload else 1)
    if posted:
        assert "report_general_stats_data" in posted[0]
        assert "multiqc_general_stats" in posted[0]["report_saved_raw_data"]
    assert (tmp_path / "multiqc_data" / "multiqc_data.json").exists() == data_dump_file
    if not data_dump_file:
        assert (tmp_path / "multiqc_data" / "multiqc_kallisto.json").exists()


@pytest.mark.parametrize("require_pdf", [False, True])
def test_require_pdf_exit_code(data_dir, tmp_path, monkeypatch, require_pdf):
    """A missing Pandoc dependency fails the run only with require_pdf, while still writing HTML and data."""
    monkeypatch.setattr("multiqc.multiqc.subprocess.call", lambda *args, **kwargs: 1)

    result = multiqc.run(
        data_dir / "modules/kallisto",
        cfg=ClConfig(output_dir=tmp_path, make_pdf=True, require_pdf=require_pdf),
        interactive=False,
    )

    assert result.sys_exit_code == (1 if require_pdf else 0)
    assert (tmp_path / "multiqc_report.html").is_file()
    assert (tmp_path / "multiqc_data" / "multiqc_data.json").is_file()


def test_require_pdf_cli_flag(data_dir, tmp_path, monkeypatch):
    """The --require-pdf flag is exposed on the CLI and changes its exit code when Pandoc is missing."""
    from click.testing import CliRunner

    from multiqc.multiqc import run_cli

    monkeypatch.setattr("multiqc.multiqc.subprocess.call", lambda *args, **kwargs: 1)
    runner = CliRunner()
    args = [
        str(data_dir / "modules/kallisto"),
        "--no-version-check",
        "--no-megaqc-upload",
        "--pdf",
        "-o",
        str(tmp_path),
    ]

    assert runner.invoke(run_cli, args).exit_code == 0
    assert runner.invoke(run_cli, [*args, "--require-pdf"]).exit_code == 1
    assert (tmp_path / "multiqc_report.html").is_file()
    assert (tmp_path / "multiqc_data" / "multiqc_data.json").is_file()
