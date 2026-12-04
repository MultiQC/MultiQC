"""Test that the sample cleaning logic works as expected."""

import pytest

from multiqc import config
from multiqc.base_module import BaseMultiqcModule


@pytest.fixture
def base_module():
    return BaseMultiqcModule()


@pytest.fixture(autouse=True)
def reset_config():
    """Reset config state after each test."""
    original_fn_clean_exts = config.fn_clean_exts[:]
    original_fn_clean_trim = config.fn_clean_trim[:]
    yield
    config.fn_clean_exts[:] = original_fn_clean_exts
    config.fn_clean_trim[:] = original_fn_clean_trim


def test_ignore_selected_name_cleaning_rules(base_module, monkeypatch):
    monkeypatch.setattr(config, "fn_clean_exts", [".gz", {"type": "truncate", "pattern": ".fastq"}])
    monkeypatch.setattr(config, "fn_clean_trim", ["prefix_", "_R1"])
    monkeypatch.setattr(config, "ignore_fn_clean_exts", [".fastq"], raising=False)
    monkeypatch.setattr(config, "ignore_fn_clean_trim", ["prefix_"], raising=False)

    assert base_module._clean_s_name("prefix_sample.fastq.gz") == "prefix_sample.fastq"
    assert base_module._clean_s_name("prefix_sample_R1.gz") == "prefix_sample"
    assert (
        base_module._clean_s_name("prefix_sample.fastq", fn_clean_exts=[".fastq"], fn_clean_trim=["prefix_"])
        == "sample"
    )


@pytest.mark.parametrize("invalid", [".fastq", {"pattern": ".fastq"}, [{"pattern": ".fastq"}]])
def test_invalid_ignore_lists_keep_default_cleaning(base_module, monkeypatch, invalid):
    monkeypatch.setattr(config, "fn_clean_exts", [".fastq"])
    monkeypatch.setattr(config, "fn_clean_trim", ["prefix_"])
    monkeypatch.setattr(config, "ignore_fn_clean_exts", invalid)
    monkeypatch.setattr(config, "ignore_fn_clean_trim", invalid)

    assert base_module._clean_s_name("prefix_sample.fastq") == "sample"


def test_no_trim(base_module):
    config.fn_clean_exts[:] = []
    config.fn_clean_trim[:] = []
    assert base_module._clean_s_name("foo.bar.fastq.gz") == "foo.bar.fastq.gz"


def test_default_trim(base_module):
    assert base_module._clean_s_name("foo.bar.fastq.gz") == "foo.bar"


def test_custom_clean_ext(base_module):
    config.fn_clean_exts = ["chop_this_off"]
    assert base_module._clean_s_name("foo.chop_this_off") == "foo"


def test_regex_keep(base_module):
    config.fn_clean_exts = [{"type": "regex_keep", "pattern": "abc..X"}]
    assert base_module._clean_s_name("foo_abc12X_bar") == "abc12X"
    assert base_module._clean_s_name("foo_abc123_bar") == "foo_abc123_bar"


def test_prepend_dirs(base_module):
    assert (
        base_module._clean_s_name(
            "foo.bar.fastq.gz",
            {"root": "path/to/dir"},
            prepend_dirs=True,
        )
        == "path | to | dir | foo.bar"
    )
