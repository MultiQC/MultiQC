import tempfile
from collections.abc import Callable
from pathlib import Path

import pytest

import multiqc
from multiqc import BaseMultiqcModule, config, parse_logs, report, reset
from multiqc.base_module import ModuleNoSamplesFound
from multiqc.core.update_config import ClConfig, update_config
from multiqc.plots.bargraph import BarPlot
from multiqc.types import Anchor, ColumnKey, SampleGroup, SectionKey

modules = [(k, entry_point) for k, entry_point in config.avail_modules.items() if k != "custom_content"]


@pytest.fixture(scope="module")
def multiqc_reset():
    reset()


@pytest.fixture(autouse=True)
def reset_config():
    """Reset config state after each test."""
    original_strict = config.strict
    original_sample_names_ignore = config.sample_names_ignore[:]
    yield
    config.strict = original_strict
    config.sample_names_ignore[:] = original_sample_names_ignore


@pytest.mark.parametrize("module_id,entry_point", modules)
def test_all_modules(module_id, entry_point, data_dir):
    """
    Verify that all modules do at least something.

    Modules can add to this test by providing more specific actions for specific files:
    e.g. if a file should be skipped, or cause a runtime error, or the raw data should
    look in a specific way.
    """

    mod_dir = data_dir / "modules" / module_id
    assert mod_dir.exists() and mod_dir.is_dir()

    config.strict = True

    report.analysis_files = [mod_dir]
    report.search_files([module_id])

    module_cls: Callable[[], BaseMultiqcModule | list[BaseMultiqcModule]] = entry_point.load()
    _module = module_cls()
    for m in _module if isinstance(_module, list) else [_module]:
        assert len(report.general_stats_data) > 0 or len(m.sections) > 0


def test_bcftools_stats_zero_depth_samples(tmp_path):
    """All-zero average depth values should still render a sequencing-depth plot."""
    stats_file = tmp_path / "rotavirus.stats.txt"
    stats_file.write_text(
        """# This file was produced by bcftools stats (1.19+htslib-1.19.1) and can be plotted using plot-vcfstats.
ID\t0\trotavirus.vcf.gz
SN\t0\tnumber of records:\t2
SN\t0\tnumber of SNPs:\t2
ST\t0\tA>C\t2
PSC\t0\tS1\t0\t0\t1\t1\t1\t0\t0.0\t0\t0\t0\t0
PSC\t0\tS2\t0\t0\t1\t1\t1\t0\t0.0\t0\t0\t0\t0
"""
    )

    report.analysis_files = [stats_file]
    report.search_files(["bcftools"])

    from multiqc.modules.bcftools.bcftools import MultiqcModule

    module = MultiqcModule()

    assert "bcftools-stats_sequencing_depth" in {section.id for section in module.sections}
    assert "bcftools-stats-sequencing-depth" in report.plot_by_id


def test_ribodetector_summary_table(data_dir):
    """Check summary columns and values against the official WT_REP1 log."""
    from multiqc.plots.violin import ViolinPlot

    config.strict = True
    report.analysis_files = [data_dir / "modules" / "ribodetector" / "WT_REP1.log"]
    report.search_files(["ribodetector"])
    module_cls: Callable[[], BaseMultiqcModule] = config.avail_modules["ribodetector"].load()
    module = module_cls()

    assert "ribodetector_summary" in {section.id for section in module.sections}
    assert "ribodetector_classification" in report.plot_by_id
    plot = report.plot_by_id[Anchor("ribodetector_classification_table")]
    assert isinstance(plot, ViolinPlot)
    assert plot.show_table_by_default

    table = plot.datasets[0].dt
    assert [(key, column.title) for _, key, column in table.get_headers_in_order()] == [
        ("total", "Total sequences"),
        ("non_rRNA", "Non-rRNA"),
        ("rRNA", "rRNA"),
        ("non_rRNA_pct", "% non-rRNA"),
        ("rRNA_pct", "% rRNA"),
    ]
    section = next(iter(table.section_by_id.values()))
    row = section.rows_by_sgroup[SampleGroup("WT_REP1")][0]
    assert row.sample == "WT_REP1"
    assert row.data.keys() == {"total", "non_rRNA", "rRNA", "non_rRNA_pct", "rRNA_pct"}
    assert row.data[ColumnKey("total")].raw == 99225
    assert row.data[ColumnKey("non_rRNA")].raw == 94264
    assert row.data[ColumnKey("rRNA")].raw == 4961
    assert row.data[ColumnKey("non_rRNA_pct")].raw == pytest.approx(100 * 94264 / 99225)
    assert row.data[ColumnKey("rRNA_pct")].raw == pytest.approx(100 * 4961 / 99225)


def test_bcftools_stats_multi_sample_hom_het_aggregation(tmp_path, caplog, monkeypatch):
    """
    For a multi-sample VCF (one 'set' with several PSC rows), the General Stats hom/het
    values must aggregate across samples rather than keeping only the last PSC row.
    """
    # PSC columns: id sample nRefHom nNonRefHom nHets nTs nTv nIndels depth nSingletons ...
    # nNonRefHom (Hom): 66, 41, 48 ; nHets (Het): 29, 16, 3 ; nRefHom (10/12/15) must be ignored.
    content = """# This file was produced by bcftools stats (1.19+htslib-1.19.1) and can be plotted using plot-vcfstats.
ID\t0\tmulti.vcf.gz
SN\t0\tnumber of records:\t100
SN\t0\tnumber of SNPs:\t90
ST\t0\tA>C\t2
PSC\t0\tS1\t10\t66\t29\t40\t26\t5\t30.0\t3\t0\t0\t0
PSC\t0\tS2\t12\t41\t16\t25\t16\t4\t28.0\t2\t0\t0\t0
PSC\t0\tS3\t15\t48\t3\t20\t10\t2\t25.0\t1\t0\t0\t0
"""

    from multiqc.modules.bcftools.bcftools import MultiqcModule
    from multiqc.types import ColumnKey

    def hom_het(method):
        report.reset()
        config.reset()
        monkeypatch.setattr(config, "bcftools", {"hom_het_aggregation": method} if method else {}, raising=False)
        stats_file = tmp_path / f"multi_{method or 'default'}.stats.txt"
        stats_file.write_text(content)
        report.analysis_files = [stats_file]
        report.search_files(["bcftools"])
        MultiqcModule()
        for section in report.general_stats_data.values():
            for rows in section.values():
                data = rows[0].data
                if ColumnKey("variations_hom") in data:
                    return data[ColumnKey("variations_hom")], data[ColumnKey("variations_het")]
        raise AssertionError("hom/het values not found in General Stats")

    # Default is mean across samples, not the last PSC row (which was 48, 3)
    hom, het = hom_het(None)
    assert hom == 52
    assert het == 16
    assert (hom, het) != (48, 3)

    assert hom_het("mean") == (52, 16)
    assert hom_het("median") == (48, 16)
    assert hom_het("sum") == (155, 48)

    with caplog.at_level("WARNING", logger="multiqc.modules.bcftools.stats"):
        assert hom_het("invalid") == (52, 16)
    assert "Unrecognised bcftools.hom_het_aggregation value 'invalid'" in caplog.text


def _run_bcftools_sites_plot(tmp_path: Path, filename: str, content: str) -> BarPlot:
    stats_file = tmp_path / filename
    stats_file.write_text(content)

    config.strict = True
    report.analysis_files = [str(stats_file)]
    report.search_files(["bcftools"])

    from multiqc.modules.bcftools.bcftools import MultiqcModule

    MultiqcModule()

    plot = report.plot_by_id[Anchor("bcftools-stats-sites")]
    assert isinstance(plot, BarPlot)
    return plot


def test_bcftools_stats_missing_genotypes(tmp_path):
    """Per-sample nMissing counts from PSC records should be plotted in Sites per sample."""
    plot = _run_bcftools_sites_plot(
        tmp_path,
        "rotavirus.stats.txt",
        "# This file was produced by bcftools stats (1.19+htslib-1.19.1) and can be plotted using plot-vcfstats.\n"
        "ID\t0\trotavirus.vcf.gz\n"
        "SN\t0\tnumber of records:\t100\n"
        "SN\t0\tnumber of SNPs:\t80\n"
        "ST\t0\tA>C\t10\n"
        "PSC\t0\tS1\t50\t10\t10\t3\t10\t5\t7.4\t10\t0\t0\t20\n"
        "PSC\t0\tS2\t60\t20\t20\t2\t39\t0\t7.6\t0\t0\t0\t0\n",
    )
    ds = plot.datasets[0]
    by_cat = {cat.name: dict(zip(ds.samples, cat.data)) for cat in ds.cats}
    pct_by_cat = {cat.name: dict(zip(ds.samples, cat.data_pct)) for cat in ds.cats}

    assert by_cat == {
        "nSNPs": {"S1": 70, "S2": 100},
        "nIndels": {"S1": 5, "S2": 0},
        "nOther": {"S1": 5, "S2": 0},
        "nMissing": {"S1": 20, "S2": 0},
    }
    assert pct_by_cat["nMissing"] == {"S1": pytest.approx(20.0), "S2": pytest.approx(0.0)}


@pytest.mark.parametrize(
    "psc_row",
    [
        "PSC\t0\tS1\t4\t2\t4\t3\t1\t0\t12.0\t1",  # legacy 11-column PSC without nMissing
        "PSC\t0\tS1\t4\t2\t4\t3\t1\t0\t12.0\t1\t0\t0\t0",  # 14-column PSC with zero nMissing
    ],
)
def test_bcftools_stats_missing_genotypes_hidden_when_absent_or_zero(tmp_path, psc_row):
    """nMissing should stay hidden when column 14 is absent or zero across all samples."""
    plot = _run_bcftools_sites_plot(
        tmp_path,
        "no_missing.stats.txt",
        "# This file was produced by bcftools stats (1.19+htslib-1.19.1) and can be plotted using plot-vcfstats.\n"
        "ID\t0\tno_missing.vcf.gz\n"
        "SN\t0\tnumber of records:\t10\n"
        "SN\t0\tnumber of SNPs:\t10\n"
        "ST\t0\tA>C\t10\n"
        f"{psc_row}\n",
    )
    assert {cat.name for cat in plot.datasets[0].cats} == {"nSNPs"}


@pytest.mark.parametrize(
    "reported,aligned,suppressed",
    [(False, 80, 20), (True, 60, 20), (False, 80, 0), (True, 80, 0), (False, 80, 80), (True, 0, 80)],
)
@pytest.mark.parametrize("overall_time", [False, True])
def test_bowtie1_suppressed_alignments(tmp_path, reported, aligned, suppressed, overall_time):
    """Suppressed reads must not also be counted as aligned in the bar plot."""
    log_file = tmp_path / "sample.bowtie.log"
    log_file.write_text(
        "# reads processed: 100\n"
        f"# reads with at least one{' reported' if reported else ''} alignment: {aligned} ({aligned:.2f}%)\n"
        "# reads that failed to align: 20 (20.00%)\n"
        + (f"# reads with alignments suppressed due to -m: {suppressed} ({suppressed:.2f}%)\n" if suppressed else "")
        + ("Overall time: 00:00:01\n" if overall_time else "")
    )
    config.strict = True
    report.analysis_files = [log_file]
    report.search_files(["bowtie1"])

    module = config.avail_modules["bowtie1"].load()()
    plot = next(iter(report.plot_by_id.values()))
    assert isinstance(plot, BarPlot)
    categories = {category.name: category.data[0] for category in plot.datasets[0].cats}

    assert categories.get("Aligned", 0) == 80 - suppressed
    assert categories["Not aligned"] == 20
    assert categories.get("Multimapped", 0) == suppressed
    assert sum(categories.values()) == 100
    assert {category.name: category.data_pct[0] for category in plot.datasets[0].cats} == categories
    assert next(iter(module.bowtie_data.values()))["reads_aligned"] == aligned


@pytest.mark.parametrize(
    "majority_pct,forward_pct,reverse_pct",
    [
        ("0.8963", "0.0753", "0.9247"),  # ngsderive < 4 writes fractions
        ("89.63%", "7.53%", "92.47%"),  # ngsderive >= 4 writes percentages
    ],
)
def test_ngsderive_percentages(tmp_path, majority_pct, forward_pct, reverse_pct):
    """Both ngsderive percentage formats must be reported as the same percentages."""
    (tmp_path / "sample.readlen.txt").write_text(
        "File\tEvidence\tMajorityPctDetected\tConsensusReadLength\n"
        f"sample.bam\t101=896300;100=103700\t{majority_pct}\t101\n"
    )
    (tmp_path / "sample.strandedness.txt").write_text(
        "File\tTotalReads\tForwardPct\tReversePct\tPredicted\n"
        f"sample.bam\t283583\t{forward_pct}\t{reverse_pct}\tStranded-Reverse\n"
    )
    config.strict = True
    report.analysis_files = [tmp_path]
    report.search_files(["ngsderive"])

    config.avail_modules["ngsderive"].load()()

    values = {}
    for rows_by_sample in report.general_stats_data.values():
        for rows in rows_by_sample.values():
            for row in rows:
                values.update({str(key): value for key, value in row.data.items()})
    assert values["majoritypctdetected"] == 89.63
    assert values["forward"] == 7.53
    assert values["reverse"] == 92.47


@pytest.mark.parametrize("module_id,entry_point", modules)
def test_ignore_samples(module_id, entry_point, data_dir):
    """
    Verify all modules call self.ignore_samples() correctly.
    """
    mod_dir = data_dir / "modules" / module_id
    assert mod_dir.exists() and mod_dir.is_dir()

    config.sample_names_ignore = ["*"]

    report.analysis_files = [mod_dir]
    report.search_files([module_id])

    module_cls: Callable[[], BaseMultiqcModule | list[BaseMultiqcModule]] = entry_point.load()
    with pytest.raises(ModuleNoSamplesFound):
        _module = module_cls()


@pytest.mark.parametrize(
    ["config_options", "expected_to_write"],
    [
        ({}, True),
        ({"make_data_dir": False}, False),
        ({"filename": "stdout"}, False),
    ],
)
def test_write_data_file(monkeypatch, tmp_path, config_options, expected_to_write):
    """
    Test module.write_data_file() write something
    """
    (tmp_path / "multiqc_tmp").mkdir()
    monkeypatch.setattr(tempfile, "mkdtemp", lambda: tmp_path / "multiqc_tmp")
    config.update(config_options)
    module = BaseMultiqcModule()
    module.write_data_file({"Sample": {"key": "value"}}, "multiqc_mymodule")

    expected_path = tmp_path / "multiqc_tmp" / "multiqc_data" / "multiqc_mymodule.txt"
    if expected_to_write:
        assert expected_path.exists()
        assert expected_path.open().read().strip() == """Sample\tkey\nSample\tvalue""".strip()
    else:
        assert not expected_path.exists()


@pytest.mark.parametrize(
    "use_filename_as_sample_name,fn_clean_sample_names,prepend_dirs,expected_sample_name",
    [
        (None, None, None, "SAMPLE_FROM_CONTENTS"),
        (True, None, None, "SAMPLE_FROM_FILENAME"),
        (None, False, None, "SAMPLE_FROM_CONTENTS.fastq.gz"),
        (True, False, None, "SAMPLE_FROM_FILENAME.stderr"),
        (None, None, True, "subdir | SAMPLE_FROM_CONTENTS"),
        (True, None, True, "subdir | SAMPLE_FROM_FILENAME"),
        (["trimmomatic"], None, None, "SAMPLE_FROM_FILENAME"),
        (["other_module"], None, None, "SAMPLE_FROM_CONTENTS"),  # Should not affect trimmomatic
    ],
)
def test_use_filename_as_sample_name(
    multiqc_reset, tmp_path, use_filename_as_sample_name, fn_clean_sample_names, prepend_dirs, expected_sample_name
):
    """
    Verify that `--fn_as_s_name`, `--fullnames`, and `--dirs` works
    """
    report.reset()

    MODULE_NAME = "trimmomatic"
    (tmp_path / "subdir").mkdir()
    input_file = tmp_path / "subdir" / "SAMPLE_FROM_FILENAME.stderr"
    input_file.write_text("""\
TrimmomaticSE: Started with arguments: SAMPLE_FROM_CONTENTS.fastq.gz
Input Reads: 39733090 Surviving: 32590558 (82.02%) Dropped: 7142532 (17.98%)
TrimmomaticSE: Completed successfully""")

    update_config(
        cfg=ClConfig(
            run_modules=[MODULE_NAME],
            use_filename_as_sample_name=use_filename_as_sample_name,
            fn_clean_sample_names=fn_clean_sample_names,
            prepend_dirs=prepend_dirs,
            dirs_depth=1 if prepend_dirs else None,
            preserve_module_raw_data=True,
        )
    )

    report.analysis_files = [input_file]
    report.search_files([MODULE_NAME])

    from multiqc.modules.trimmomatic.trimmomatic import MultiqcModule

    m = MultiqcModule()

    assert m.saved_raw_data is not None
    assert expected_sample_name in m.saved_raw_data[f"multiqc_{MODULE_NAME}"]


@pytest.mark.parametrize(
    # Custom anchors are used to suffix the write_data_file fn (= saved_raw_data key)
    # If custom anchor is not provided for a repeated module, it is added for the second occurent
    # by sanitising the module id (e.g. adapterremoval -> adapterremoval-1
    "anchors,expected_raw_data_keys",
    [
        (
            ["my_anchor_se", "my_anchor_pe"],
            ["multiqc_adapter_removal_my_anchor_se", "multiqc_adapter_removal_my_anchor_pe"],
        ),
        ([None, None], ["multiqc_adapter_removal", "multiqc_adapter_removal_adapterremoval-1"]),
    ],
)
def test_path_filters(multiqc_reset, tmp_path, data_dir, anchors, expected_raw_data_keys):
    search_path = data_dir / "modules" / "adapterremoval"
    assert search_path.exists() and search_path.is_dir()

    expected_pe_files = {
        "paired_end_collapsed/pec1.settings",
        "paired_end_collapsed/pec2.settings",
        "paired_end_noncollapsed/penc1.settings",
        "paired_end_noncollapsed/penc2.settings",
    }
    expected_se_files = {
        "single_end/se.settings",
    }

    assert all((search_path / fn).exists() for fn in expected_pe_files)
    assert all((search_path / fn).exists() for fn in expected_pe_files)

    parse_logs(
        search_path,
        module_order=[
            {
                "adapterremoval": {
                    "name": "adapterremoval (single end)",
                    "anchor": anchors[0],
                    "path_filters": ["*/se.*"],
                },
            },
            {
                "adapterremoval": {
                    "name": "adapterremoval (paired end)",
                    "anchor": anchors[1],
                    "path_filters": ["*/pec?.*", "*/penc?.*"],
                },
            },
        ],
        preserve_module_raw_data=True,
        strict=True,
    )

    assert len(report.modules) == 2
    assert len(report.general_stats_data) == 2
    assert report.modules[0].name == "adapterremoval (single end)"
    assert report.modules[1].name == "adapterremoval (paired end)"
    assert report.modules[0].saved_raw_data is not None
    assert report.modules[1].saved_raw_data is not None
    assert report.modules[0].saved_raw_data[expected_raw_data_keys[0]].keys() == {
        Path(fn).name for fn in expected_se_files
    }
    assert report.modules[1].saved_raw_data[expected_raw_data_keys[1]].keys() == {
        Path(fn).name for fn in expected_pe_files
    }
    assert set(report.general_stats_data[SectionKey(anchors[0] or "adapterremoval")].keys()) == {
        Path(fn).name for fn in expected_se_files
    }
    assert set(report.general_stats_data[SectionKey(anchors[1] or "adapterremoval-1")].keys()) == {
        Path(fn).name for fn in expected_pe_files
    }


@pytest.mark.parametrize("repeat_module", [False, True])
def test_top_modules_do_not_add_unfiltered_run(tmp_path, repeat_module):
    """Top modules omitted from module_order must only run with their configured filters."""
    import yaml

    for name in ["raw", "trimmed", "unwanted"]:
        (tmp_path / f"{name}.stderr").write_text(
            f"TrimmomaticSE: Started with arguments: {name}.fastq.gz\n"
            "Input Reads: 100 Surviving: 90 (90.00%) Dropped: 10 (10.00%)\n"
            "TrimmomaticSE: Completed successfully\n"
        )

    names = ["raw", "trimmed"] if repeat_module else ["raw"]
    config_file = tmp_path / "config.yaml"
    config_file.write_text(
        yaml.safe_dump(
            {
                "module_order": ["cutadapt"],
                "top_modules": [
                    {
                        "trimmomatic": {
                            "name": f"Trimmomatic ({name})",
                            "anchor": f"trimmomatic_{name}",
                            "path_filters": [f"*/{name}.stderr"],
                        }
                    }
                    for name in names
                ],
            }
        )
    )

    parse_logs(
        tmp_path,
        config_files=[config_file],
        run_modules=["trimmomatic"],
        no_version_check=True,
        strict=True,
    )

    assert [m.anchor for m in report.modules] == [f"trimmomatic_{name}" for name in names]
    for module, name in zip(report.modules, names):
        assert module.saved_raw_data is not None
        assert set(module.saved_raw_data[f"multiqc_trimmomatic_trimmomatic_{name}"]) == {name}


def test_fastqc_repeated_module_length_plot_data_files(tmp_path):
    """Each FastQC instance saves its sequence length distribution under its own anchor."""
    for group in ["raw", "trimmed"]:
        group_dir = tmp_path / "input" / group
        group_dir.mkdir(parents=True)
        (group_dir / "fastqc_data.txt").write_text(
            "##FastQC\t0.12.1\n"
            ">>Basic Statistics\tpass\n"
            "#Measure\tValue\n"
            f"Filename\t{group}_sample.fastq\n"
            "File type\tConventional base calls\n"
            "Encoding\tSanger / Illumina 1.9\n"
            "Total Sequences\t10\n"
            "Sequences flagged as poor quality\t0\n"
            "Sequence length\t30-50\n"
            "%GC\t50\n"
            ">>END_MODULE\n"
            ">>Sequence Length Distribution\tpass\n"
            "#Length\tCount\n"
            "30-40\t4\n"
            "40-50\t6\n"
            ">>END_MODULE\n"
        )

    output = tmp_path / "output"
    result = multiqc.run(
        tmp_path / "input",
        cfg=ClConfig(
            output_dir=output,
            strict=True,
            no_version_check=True,
            no_ai=True,
            module_order=[
                {"fastqc": {"name": "FastQC (raw)", "anchor": "fastqc_raw", "path_filters": ["*/raw/*"]}},
                {"fastqc": {"name": "FastQC (trimmed)", "anchor": "fastqc_trimmed", "path_filters": ["*/trimmed/*"]}},
            ],
        ),
    )
    assert result.sys_exit_code == 0

    data_dir = output / "multiqc_data"
    for group in ["raw", "trimmed"]:
        counts = data_dir / f"fastqc_{group}_sequence_length_distribution_plot_Counts.txt"
        assert counts.read_text().splitlines()[1].split("\t")[0] == f"{group}_sample"
    assert not list(data_dir.glob("fastqc_sequence_length_distribution_plot*"))
