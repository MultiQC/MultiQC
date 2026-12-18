import json
import logging
from pathlib import Path
from unittest.mock import Mock

import pytest

from multiqc.modules.cellranger import multi


def multi_html(payload, *, indent=None):
    return f"<script>\nconst data = {json.dumps(payload, indent=indent)};\n</script>"


@pytest.mark.parametrize("indent", [None, 2], ids=["one-line", "multiline"])
def test_extract_web_summary(tmp_path, indent):
    payload = {"pipeline_version": "10.1.0"}
    assert multi._extract_web_summary_data(multi_html(payload, indent=indent), tmp_path / "summary.html") == payload


@pytest.mark.parametrize(
    ("html", "reason"),
    [
        ("<script></script>", "Missing const data assignment"),
        (multi_html({}) + "\n" + multi_html({}), "multiple const data assignments"),
        ('<script>\nconst data = {"ok":', "Invalid or truncated JSON"),
        ('<script>\nconst data = {"ok": tru};\n</script>', "Invalid or truncated JSON"),
        (multi_html([]), "Expected a JSON object"),
        (multi_html({}).removesuffix("</script>"), "Expected a closing </script>"),
    ],
    ids=["missing", "duplicate", "truncated", "invalid", "not-object", "unclosed-script"],
)
def test_extract_web_summary_errors_include_path(tmp_path, html, reason):
    path = tmp_path / "summary.html"
    with pytest.raises(ValueError) as error:
        multi._extract_web_summary_data(html, path)
    assert str(error.value).startswith(f"{path}: ")
    assert reason in str(error.value)


@pytest.mark.parametrize(
    ("second", "expected"),
    [({"x": [2, 3], "y": [8, 5]}, [{1: 10, 2: 8, 3: 5}]), ({"x": [3], "y": [5]}, [{1: 10, 2: 8}, {3: 5}])],
    ids=["shared-endpoint", "gap"],
)
def test_merge_barcode_traces(second, expected):
    assert multi._merge_barcode_traces([{"x": [1, 2], "y": [10, 8]}, second]) == expected


def sample_entry(cells, median=None):
    values = [("total_singlets", "Cells", cells)]
    if median is not None:
        values.append(("median_genes_per_singlet", "Median genes per cell", median))
    return {
        "data": {"id": "sample"},
        "metrics": [
            {
                "library_type": "Gene Expression",
                "category": "Cells",
                "key": key,
                "value": value,
                "config": {"header": title, "type": "FloatAsInt", "alerts": []},
            }
            for key, title, value in values
        ],
    }


@pytest.fixture
def payload():
    return {
        "pipeline_version": "10.1.0",
        "library": {"data": {}, "metrics": []},
        "per_sample": [sample_entry(1125, 4.0)],
        "experimental_design": dict.fromkeys(multi.DESIGN_FIELDS),
    }


def candidate(path: Path, payload):
    return {"root": str(path.parent), "fn": path.name, "f": multi_html(payload)}


@pytest.fixture
def module(monkeypatch):
    monkeypatch.setattr(multi.table, "plot", lambda rows, headers, config: rows)
    double = Mock(
        spec_set=[
            "find_log_files",
            "clean_s_name",
            "ignore_samples",
            "add_software_version",
            "add_data_source",
            "general_stats_addcols",
            "add_section",
            "write_data_file",
        ]
    )
    double.clean_s_name.side_effect = lambda sample, file: sample
    double.ignore_samples.side_effect = lambda rows: rows
    return double


@pytest.mark.parametrize("version", ["10.1.0", "10.1.1"])
def test_supported_version(tmp_path, payload, module, caplog, version):
    payload["pipeline_version"] = version
    source = candidate(tmp_path / "supported.html", payload)
    module.find_log_files.return_value = [source]
    with caplog.at_level(logging.WARNING, logger=multi.__name__):
        assert multi.parse_multi_html(module) == 1
    assert not caplog.records
    module.add_software_version.assert_called_once_with(version, "sample")
    module.add_data_source.assert_called_once_with(source, "sample", module="cellranger", section="multi")
    assert module.general_stats_addcols.call_args.args[0] == {"sample": {"cells": 1125, "median genes/cell": 4.0}}


@pytest.mark.parametrize("version", ["9.0.1", "10.10.0", "cellranger-8.0.1"])
def test_unsupported_version(tmp_path, payload, module, caplog, version):
    if version == "cellranger-8.0.1":
        payload.clear()
        payload["data"] = {"sample_websummary": {"header_info": {"Pipeline Version": version}}}
        message = "Unsupported legacy Cell Ranger multi format"
    else:
        payload["pipeline_version"] = version
        message = "Unsupported Cell Ranger multi version"
    path = tmp_path / "unsupported.html"
    module.find_log_files.return_value = [candidate(path, payload)]
    with caplog.at_level(logging.WARNING, logger=multi.__name__):
        assert multi.parse_multi_html(module) == 0
    (warning,) = caplog.messages
    assert all(text in warning for text in (str(path), version, message))
    module.add_software_version.assert_not_called()
    module.add_data_source.assert_not_called()
    module.general_stats_addcols.assert_not_called()
    module.write_data_file.assert_not_called()


@pytest.mark.parametrize("same_file", [False, True], ids=["two-files", "same-file"])
def test_duplicate_sample_keeps_first_data_source_and_version(tmp_path, payload, module, caplog, same_file):
    first = tmp_path / "first.html"
    second = first if same_file else tmp_path / "second.html"
    duplicate = sample_entry(9999)
    if same_file:
        payload["per_sample"].append(duplicate)
    source = candidate(first, payload)
    module.find_log_files.return_value = [source]
    if not same_file:
        module.find_log_files.return_value.append(
            candidate(second, {**payload, "pipeline_version": "10.1.1", "per_sample": [duplicate]})
        )
    with caplog.at_level(logging.WARNING, logger=multi.__name__):
        assert multi.parse_multi_html(module) == 1
    assert caplog.messages == [
        f"Duplicate sample name 'sample' in Cell Ranger multi reports: keeping {first}, skipping {second}"
    ]
    module.add_data_source.assert_called_once_with(source, "sample", module="cellranger", section="multi")
    module.add_software_version.assert_called_once_with("10.1.0", "sample")
    assert module.general_stats_addcols.call_args.args[0] == {"sample": {"cells": 1125, "median genes/cell": 4.0}}
    module.write_data_file.assert_called_once_with(
        {"sample": {"cells": 1125, "median-genes-per-cell": 4.0}}, "multiqc_cellranger_gex_cells"
    )


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (True, "Enabled"),
        ("TRUE", "Enabled"),
        ("Yes", "Enabled"),
        (False, "Disabled"),
        ("FALSE", "Disabled"),
        ("No", "Disabled"),
        ("18,065", "18,065"),
    ],
)
def test_format_parameter_value(value, expected):
    assert multi._format_parameter_value(value) == expected


@pytest.fixture
def reads_identity():
    return multi._MetricIdentity("Cells", None, None, "read_count", "Reads", 1, "value")


def test_column_keys_disambiguate_in_either_order(reads_identity):
    other = reads_identity._replace(metric_key="total_reads")
    expected = {reads_identity: "reads__metric-read-count", other: "reads__metric-total-reads"}
    assert multi._metric_column_keys([reads_identity], "reads-table") == {reads_identity: "reads"}
    assert multi._metric_column_keys([reads_identity, other], "reads-table") == expected
    assert multi._metric_column_keys([other, reads_identity], "reads-table") == expected


def test_column_keys_reject_residual_collision(reads_identity):
    other = reads_identity._replace(metric_key="read-count")
    with pytest.raises(ValueError, match="column key collision.*reads-table.*reads__metric-read-count") as error:
        multi._metric_column_keys([reads_identity, other], "reads-table")
    assert repr(reads_identity) in str(error.value)
    assert repr(other) in str(error.value)


@pytest.mark.parametrize("secondary_collision", [False, True])
def test_duplicate_titles_are_unique_in_either_order(secondary_collision):
    titles = {"reads-a": "Reads", "reads-b": "Reads", "other": "Other"}
    expected = {"reads-a": "Reads [reads-a]", "reads-b": "Reads [reads-b]", "other": "Other"}
    if secondary_collision:
        titles["literal"] = "Reads [reads-a]"
        expected["reads-a"] = "Reads [reads-a] [reads-a]"
        expected["literal"] = "Reads [reads-a] [literal]"
    headers = {key: {"title": title, "description": ""} for key, title in titles.items()}
    for ordered in (headers, dict(reversed(list(headers.items())))):
        assert {key: header["title"] for key, header in multi._html_table_headers(ordered).items()} == expected


def threshold_config(metric_type, warn, error):
    return {
        "type": metric_type,
        "alerts": [{"if_metric_is": None, "conditions": {}, "warn_threshold": warn, "error_threshold": error}],
    }


def test_percent_thresholds_scale_and_use_inclusive_warning():
    formatting = multi._threshold_formatting(threshold_config("Percent", 0.7, 0.5), "fraction_reads")
    assert formatting["cond_formatting_rules"] == {
        "cellranger_multi_warn": [{"le": 70}],
        "cellranger_multi_error": [{"lt": 50}],
    }


def test_vdj_threshold_is_strictly_less_than():
    formatting = multi._threshold_formatting(threshold_config("usize", 10, None), "vdj_filtered_bcs")
    assert formatting["cond_formatting_rules"] == {"cellranger_multi_warn": [{"lt": 10}]}


def test_threshold_rules_are_dropped_when_samples_disagree():
    first = multi._threshold_formatting(threshold_config("Percent", 0.7, 0.5), "fraction_reads")
    second = multi._threshold_formatting(threshold_config("Percent", 0.8, 0.5), "fraction_reads")
    assert multi._consistent_threshold_formatting(first, first) == first
    assert multi._consistent_threshold_formatting(second, first) == {}
