import json
import os

import pytest

import multiqc
from multiqc import report
from multiqc.core.update_config import ClConfig
from multiqc.plots import table
from multiqc.types import Anchor


def test_multiqc_run(data_dir, tmp_path):
    """
    Verify HTML and data directory with default names are written to current dir
    """
    os.chdir(tmp_path)

    files_before = set(os.listdir(os.getcwd()))

    multiqc.run(
        data_dir / "modules" / "fastp" / "SAMPLE.json",
        cfg=ClConfig(run_modules=["fastp"]),
    )

    files_after = set(os.listdir(os.getcwd()))
    assert files_after - files_before == {"multiqc_report.html", "multiqc_data"}


@pytest.mark.parametrize("clean_up", [True, False])
def test_multiqc_run_no_analysis_found(monkeypatch, tmp_path, clean_up):
    """
    Verify that an error is raised when a module is not found
    """
    import tempfile

    report_tmp_dir = tmp_path / "report_tmp"
    report_tmp_dir.mkdir()
    monkeypatch.setattr(tempfile, "mkdtemp", lambda: report_tmp_dir)

    nonexistent_file = tmp_path / "nonexistent"
    result = multiqc.run(nonexistent_file, clean_up=clean_up)

    assert result.sys_exit_code == 1
    assert result.message == "No analysis results found"
    if clean_up:
        assert not report_tmp_dir.exists()
    else:
        assert report_tmp_dir.exists()


def test_parse_logs_fn_clean_exts(data_dir):
    multiqc.parse_logs(
        data_dir / "modules/fastp/SAMPLE.json",
        data_dir / "modules/fastp/single_end",
        extra_fn_clean_exts=["_1", "_S10_R1_001", "_S10_R2_001"],
    )
    assert multiqc.list_samples() == ["SRR5442949", "smalltest"]
    assert multiqc.list_modules() == ["fastp"]


def test_parse_logs_ignore_samples(data_dir):
    multiqc.parse_logs(
        data_dir / "modules/quast/full_metaquast_run",
        ignore_samples=["meta_contigs_2"],
    )

    assert multiqc.list_samples() == ["meta_contigs_1"]
    assert multiqc.list_modules() == ["quast"]


def test_custom_module(tmp_path):
    module = multiqc.BaseMultiqcModule(name="my-module", anchor=Anchor("custom_data"))
    module.add_section(
        name="Custom Section",
        description="Custom description",
        helptext="Custom help",
        plot=table.plot(
            data={"sample1": {"x": 1, "y": 2}, "sample2": {"x": 3, "y": 4}},
            headers={"Header1": {"title": "Custom title"}},
            pconfig={
                "name": "Custom table",
                "headers": ["Header1", "Header2"],
                "rows": [["Row1", "Row2"]],
            },
        ),
    )
    report.modules = [module]
    # Should not error:
    multiqc.write_report(force=True, output_dir=str(tmp_path), make_data_dir=False, make_report=False)


def test_parse_parquet(tmp_path):
    """
    Verify parse_data_json correctly loads data and list functions work
    """
    # First generate a report with data to load
    multiqc.parse_logs(tmp_path, run_modules=["custom_content"])

    # Create a simple custom section with a plot
    module = multiqc.BaseMultiqcModule(name="test-module", anchor=Anchor("test_module"))
    module.add_section(
        name="Test Plot Section",
        plot=table.plot(
            data={"sample1": {"metric1": 10, "metric2": 20}, "sample2": {"metric1": 30, "metric2": 40}},
            headers={"metric1": {"title": "Metric 1"}, "metric2": {"title": "Metric 2"}},
            pconfig={"id": "test_table", "title": "Test Module: Test Table"},
        ),
    )
    report.modules = [module]
    assert multiqc.list_modules() == ["test_module"]
    assert multiqc.list_samples() == ["sample1", "sample2"]

    # Write the report to create multiqc_data.json
    multiqc.write_report(force=True, output_dir=str(tmp_path))

    # Reset
    multiqc.reset()
    assert multiqc.list_modules() == []
    assert multiqc.list_samples() == []

    # Load data from the JSON file
    multiqc.parse_logs(tmp_path / "multiqc_data" / "multiqc.parquet")

    # Verify data was loaded correctly
    assert "sample1" in multiqc.list_samples()
    assert "sample2" in multiqc.list_samples()
    assert "test_module" in multiqc.list_modules()

    # Verify plots were loaded
    plots = multiqc.list_plots()
    assert "test_module" in plots
    assert "Test Plot Section" in plots["test_module"] or any(
        isinstance(item, dict) and "Test Plot Section" in item for item in plots["test_module"]
    )


def test_software_versions_section(data_dir, tmp_path, capsys):
    multiqc.parse_logs(data_dir / "modules/fastp")
    multiqc.parse_logs(data_dir / "modules/bcftools")
    multiqc.write_report(filename="stdout")  # triggers adding software_versions module
    assert multiqc.list_modules() == ["fastp", "bcftools", "multiqc_software_versions"]


def test_write_report_multiple_times(data_dir, tmp_path):
    multiqc.parse_logs(data_dir / "modules/fastp")
    multiqc.write_report(output_dir=str(tmp_path))
    assert multiqc.list_modules() == ["fastp", "multiqc_software_versions"]

    multiqc.parse_logs(data_dir / "modules/bcftools")
    multiqc.write_report(output_dir=str(tmp_path))
    assert multiqc.list_modules() == ["fastp", "bcftools", "multiqc_software_versions"]


def test_write_report_multiple_times_valid_json(data_dir, tmp_path):
    """The last raw data keys have no JSON file on the third write, which must not leave a trailing comma"""
    multiqc.parse_logs(data_dir / "modules/fastp")
    multiqc.write_report(output_dir=str(tmp_path / "a"))
    multiqc.parse_logs(data_dir / "modules/bcftools")
    multiqc.write_report(output_dir=str(tmp_path / "b"))
    multiqc.write_report(output_dir=str(tmp_path / "c"))
    for out in ["a", "b", "c"]:
        with open(tmp_path / out / "multiqc_data" / "multiqc_data.json") as f:
            assert "report_saved_raw_data" in json.load(f)


def test_run_twice(data_dir, tmp_path):
    from multiqc import multiqc
    from multiqc.core.update_config import ClConfig

    data_dir = data_dir / "custom_content/with_config/run_concordance"
    os.chdir(tmp_path)
    multiqc.run(  # pylint: disable=no-member
        data_dir / "run_concordance.txt",
        cfg=ClConfig(
            strict=True,
            force=True,
            config_files=[data_dir / "multiqc_config.yaml"],
        ),
    )
    assert (tmp_path / "multiqc_report.html").is_file()
    assert (tmp_path / "multiqc_data").is_dir()

    multiqc.run(  # pylint: disable=no-member
        data_dir / "run_concordance.txt",
        cfg=ClConfig(
            strict=True,
            force=True,
            config_files=[data_dir / "multiqc_config.yaml"],
        ),
    )
    assert (tmp_path / "multiqc_report.html").is_file()
    assert (tmp_path / "multiqc_data").is_dir()


def test_user_config(tmp_path, capsys):
    import multiqc

    config_yml = tmp_path / "custom_config.yml"
    expected_title = "Custom Title"
    config_yml.write_text(f'title: "{expected_title}"')

    data_file = tmp_path / "data_mqc.txt"
    data_file.write_text("sample1\t100\nsample2\t200\n")

    multiqc.load_config(config_yml)
    assert multiqc.config.title == expected_title

    multiqc.parse_logs(data_file)
    assert multiqc.config.title == expected_title

    multiqc.write_report(output_dir=str(tmp_path / "output"))
    assert multiqc.config.title == expected_title

    config_yml2 = tmp_path / "custom_config2.yml"
    config_yml2.write_text("""table_cond_formatting_rules:
  column:
    pass:
      - gt: 50
    """)
    multiqc.load_config(config_yml2)
    assert multiqc.config.title == expected_title
    assert multiqc.config.table_cond_formatting_rules["column"]["pass"] == [{"gt": 50}]

    multiqc.parse_logs(data_file)
    assert multiqc.config.title == expected_title
    assert multiqc.config.table_cond_formatting_rules["column"]["pass"] == [{"gt": 50}]

    multiqc.write_report(output_dir=str(tmp_path / "output"))
    assert multiqc.config.title == expected_title
    assert multiqc.config.table_cond_formatting_rules["column"]["pass"] == [{"gt": 50}]


def test_get_general_stats_grouped_samples(data_dir, tmp_path):
    cfg = tmp_path / "multiqc_config.yaml"
    cfg.write_text('table_sample_merge:\n  R1: "_1"\n  R2: "_2"\n')
    multiqc.parse_logs(
        data_dir / "modules/fastqc/groups/test_1_fastqc.zip",
        data_dir / "modules/fastqc/groups/test_2_fastqc.zip",
        data_dir / "modules/fastqc/groups/single_fastqc.zip",
        config_files=[cfg],
        run_modules=["fastqc"],
        no_version_check=True,
        strict=True,
    )
    # Raw FastQC reports each contain 266736 reads, with 50% and 48% GC.
    stats = multiqc.get_general_stats_data()
    assert stats["test"]["FastQC.total_sequences"] == 533472
    assert stats["test"]["FastQC.percent_gc"] == 49
    assert stats["test R1"]["FastQC.total_sequences"] == 266736
    assert stats["test R1"]["FastQC.percent_gc"] == 50
    assert stats["test R2"]["FastQC.total_sequences"] == 266736
    assert stats["test R2"]["FastQC.percent_gc"] == 48
    assert stats["single"]["FastQC.total_sequences"] == 266736
    assert stats["single"]["FastQC.percent_gc"] == 50
    for sample, data in stats.items():
        assert multiqc.get_general_stats_data(sample=sample) == data
    assert multiqc.get_general_stats_data(sample="missing") == {}
