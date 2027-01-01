"""
Test multiqc running in the command line
"""

import json
import os
import subprocess

import pytest

import multiqc
from multiqc.core.update_config import ClConfig


@pytest.fixture()
def single_module_dir(data_dir):
    inp_dir = data_dir / "modules" / "kallisto"
    assert inp_dir.exists() and inp_dir.is_dir()
    return inp_dir


def test_commandline(single_module_dir, tmp_path):
    """
    Verify that calling `multiqc .` in command line works, returns code 1 and generates the report and data folders.
    Also verify that passing a directory as an argument works.
    """
    subprocess.run(["multiqc", single_module_dir, "--filename", "report"], cwd=tmp_path, check=True)

    assert set(os.listdir(tmp_path)) == {"report.html", "report_data"}
    assert (tmp_path / "report.html").is_file()
    assert (tmp_path / "report_data").is_dir()
    assert (tmp_path / "report_data" / "multiqc_data.json").is_file()
    # Test that json can be parsed
    with open(tmp_path / "report_data" / "multiqc_data.json", "r") as f:
        data = json.load(f)
    assert "report_general_stats_data" in data
    assert "config_analysis_dir" in data
    assert "report_saved_raw_data" in data
    assert "multiqc_general_stats" in data["report_saved_raw_data"]


@pytest.mark.parametrize("data_format,data_dump_file", [("json", True), ("tsv", False)])
def test_raw_data_json_leaves_data_files_alone(single_module_dir, tmp_path, data_format, data_dump_file):
    """Raw data JSON copies for multiqc_data.json must not delete module data files or leak into multiqc_data"""
    multiqc.run(
        single_module_dir,
        cfg=ClConfig(
            output_dir=tmp_path,
            data_format=data_format,
            cl_config=[f"data_dump_file: {str(data_dump_file).lower()}"],
        ),
    )

    files = {p.name for p in (tmp_path / "multiqc_data").iterdir()}
    ext = "json" if data_format == "json" else "txt"
    for stem in ("multiqc_kallisto", "multiqc_general_stats"):
        assert {f for f in files if f.startswith(f"{stem}.")} == {f"{stem}.{ext}"}


@pytest.mark.parametrize("clean_up", [True, False])
def test_tmpdir_envvar(single_module_dir, tmp_path, clean_up):
    """
    Verify that the TMPDIR environment variable is respected
    """

    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    os.environ["TMPDIR"] = str(tmp_dir)

    cwd_dir = tmp_path / "cwd"
    cwd_dir.mkdir()

    cmd = ["multiqc", single_module_dir]
    if not clean_up:
        cmd.append("--no-clean-up")
    subprocess.run(cmd, cwd=cwd_dir, check=True)

    assert set(os.listdir(cwd_dir)) == {"multiqc_report.html", "multiqc_data"}
    if clean_up:
        assert set(os.listdir(tmp_dir)) == set()
    else:
        assert set(os.listdir(tmp_dir)) != set()


def test_wrong_module(tmp_path):
    """
    Verify that an error is raised when a module is unknown
    """
    result = subprocess.run(
        ["multiqc", tmp_path, "--no-ansi", "-m", "not_a_module"],
        cwd=tmp_path,
        check=False,
        capture_output=True,
    )
    assert result.returncode != 0
    err = result.stderr.decode()
    assert "Invalid value for '-m' / '--module': 'not_a_module' is not one of" in err


def test_unknown_command_line_option(tmp_path):
    result = subprocess.run(
        ["multiqc", tmp_path, "--no-ansi", "--unknown-command-line-flag"],
        cwd=tmp_path,
        check=False,
        capture_output=True,
    )
    assert result.returncode != 0
    err = result.stderr.decode()
    # Click 8.1: "No such option: --unknown-command-line-flag"
    # Click 8.2+: "No such option '--unknown-command-line-flag'."
    assert "No such option" in err and "--unknown-command-line-flag" in err


def test_no_files_found(tmp_path):
    """
    Verify that an error is raised when no files are found
    """
    result = subprocess.run(
        ["multiqc", "--no-ansi", tmp_path],
        cwd=tmp_path,
        check=False,
        capture_output=True,
    )
    assert result.returncode == 0
    err = result.stderr.decode()
    assert "No analysis results found" in err


@pytest.mark.parametrize("flags", [["-vv"], ["-v", "-v"], ["--verbose", "--verbose"]])
def test_repeated_verbose_flags(tmp_path, flags):
    result = subprocess.run(
        ["multiqc", "--no-version-check", "--no-ansi", *flags, tmp_path],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "[DEBUG" in result.stderr
    assert "No analysis results found" in result.stderr
