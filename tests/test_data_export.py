import multiqc
from multiqc import report
from multiqc.core.update_config import ClConfig


def test_report_state_maps_plots_and_general_stats_to_modules(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "bars_mqc.tsv").write_text("# plot_type: 'bargraph'\n# id: 'my_bars'\nSample\ta\nsample_a\t1\n")
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json", tmp_path, cfg=ClConfig(output_dir=tmp_path / "out", strict=True)
    )

    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)

    assert report.general_stats_modules == {"fastp": "fastp", "custom_content": "custom_content"}

    module_by_plot = {s.plot_anchor: s.module_anchor for m in report.modules for s in m.sections if s.plot_anchor}
    assert "general_stats_table" in report.current_plot_inputs
    assert {module_by_plot.get(a) for a in report.current_plot_inputs} == {"fastp", "my_bars", None}


def test_module_provenance_survives_parquet_rerun(data_dir, tmp_path):
    (tmp_path / "gs_mqc.tsv").write_text("# plot_type: 'generalstats'\nSample\tcc_metric\nsample_a\t1\n")
    (tmp_path / "bars_mqc.tsv").write_text("# plot_type: 'bargraph'\n# id: 'my_bars'\nSample\ta\nsample_a\t1\n")
    multiqc.run(
        data_dir / "modules/fastp/SAMPLE.json", tmp_path, cfg=ClConfig(output_dir=tmp_path / "run_a", strict=True)
    )
    gs_modules = dict(report.general_stats_modules)

    multiqc.run(
        tmp_path / "run_a" / "multiqc_data" / "multiqc.parquet",
        cfg=ClConfig(output_dir=tmp_path / "run_b", strict=True),
    )
    modules = {str(m.anchor): m for m in report.modules}
    assert (modules["fastp"].origin, modules["fastp"].custom_content) == ("multiqc", False)
    assert (modules["my_bars"].origin, modules["my_bars"].custom_content) == ("multiqc", True)
    assert report.general_stats_modules == gs_modules
