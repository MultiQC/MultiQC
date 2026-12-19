import pytest

from .conftest import FGBIO_ERROR_RATE, general_stats

CLIP = (
    "read_type\treads\treads_unmapped\treads_clipped_pre\treads_clipped_post\treads_clipped_five_prime"
    "\treads_clipped_three_prime\treads_clipped_overlapping\treads_clipped_extending\tbases\tbases_clipped_pre"
    "\tbases_clipped_post\tbases_clipped_five_prime\tbases_clipped_three_prime\tbases_clipped_overlapping"
    "\tbases_clipped_extending\n"
    "Fragment\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n"
    "All\t100\t0\t0\t30\t5\t10\t12\t3\t10000\t0\t400\t50\t100\t200\t50\n"
)
FILTER = "total_reads\tpassed_reads\tfailed_reads\tpass_rate\n1000\t900\t100\t0.9\n"
COPY_UMI = "total_records\trx_written\trx_overwritten\tnames_trimmed\n100\t100\t4\t100\n"
RETAG = "operation\tkind\trecords_applied\tdst_overwritten\tsrc_missing\nRX::copy::BX\tcopy\t90\t0\t10\n"
DOWNSAMPLE = "family_size\tcount\n1\t40\n2\t10\n"
FAMILY_SIZES = "family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n1\t60\t0.6\t1\n"


def test_small_command_metrics(run_fgumi):
    # One file per tool; names end in plain ".txt" so MultiQC's default cleaning yields exactly these samples.
    module = run_fgumi(
        {"Clip1.txt": CLIP, "Filt1.txt": FILTER, "Copy1.txt": COPY_UMI, "Retag1.txt": RETAG, "Down1.txt": DOWNSAMPLE}
    )
    raw = module.saved_raw_data
    # Data files are flat {sample: {column: value}} tables, with fgumi's own column names.
    clip = raw["multiqc_fgumi_clip"]["Clip1"]
    assert {k: clip[f"All_reads_clipped_{k}"] for k in ("five_prime", "three_prime", "overlapping", "extending")} == {
        "five_prime": 5,
        "three_prime": 10,
        "overlapping": 12,
        "extending": 3,
    }
    assert general_stats("Filt1")["pass_rate"] == pytest.approx(90.0)
    filt = raw["multiqc_fgumi_filter"]["Filt1"]
    assert (filt["passed"], filt["failed"]) == (900, 100)
    assert filt["pass_rate"] == pytest.approx(90.0)
    assert raw["multiqc_fgumi_copy_umi"]["Copy1"] == {"rx_written": 100, "rx_overwritten": 4, "names_trimmed": 100}
    assert raw["multiqc_fgumi_retag"]["Retag1 (RX::copy::BX)"]["records_applied"] == 90
    assert raw["multiqc_fgumi_downsample"]["Down1"] == {1: 40, 2: 10}


def test_downsample_pattern_does_not_steal_family_size_histograms(run_fgumi):
    module = run_fgumi({"S1.family_sizes.txt": FAMILY_SIZES})
    assert module.samples_parsed_by_tool["family_sizes"] == {"S1"}
    assert module.samples_parsed_by_tool["commands"] == set()


LEGACY_FILTER = "total_reads\t1000\npassed_reads\t900\nfailed_reads\t100\npass_rate\t0.9000\n"


def test_filter_stats_legacy_headerless_layout(run_fgumi):
    # fgumi <= 0.7.0 writes filter --stats as headerless key/value rows.
    module = run_fgumi({"Filt1.txt": LEGACY_FILTER})
    filt = module.saved_raw_data["multiqc_fgumi_filter"]["Filt1"]
    assert (filt["passed"], filt["failed"]) == (900, 100)
    assert filt["pass_rate"] == pytest.approx(90.0)


def test_clip_file_without_all_row_warns(run_fgumi, caplog):
    no_all = "\n".join(line for line in CLIP.splitlines() if not line.startswith("All")) + "\n"
    module = run_fgumi({"Clip1.txt": no_all, "Filt1.txt": FILTER})
    assert any("Clip1.txt" in r.message and "All" in r.message for r in caplog.records)
    assert module.samples_parsed_by_tool["commands"] == {"Filt1"}
    assert "multiqc_fgumi_clip" not in module.saved_raw_data


def test_retag_honours_sample_filters_on_the_sample_name(run_fgumi):
    from multiqc import config

    original = config.sample_names_only_include
    config.sample_names_only_include = ["Retag1"]
    try:
        module = run_fgumi({"Retag1.txt": RETAG, "Filt1.txt": FILTER})
    finally:
        config.sample_names_only_include = original
    assert module.samples_parsed_by_tool["commands"] == {"Retag1"}
    assert list(module.saved_raw_data["multiqc_fgumi_retag"]) == ["Retag1 (RX::copy::BX)"]


def test_retag_keeps_a_repeated_operation(run_fgumi):
    rows = RETAG + "RX::copy::BX\tcopy\t80\t80\t0\n"
    module = run_fgumi({"Retag1.txt": rows})
    retag = module.saved_raw_data["multiqc_fgumi_retag"]
    assert retag["Retag1 (RX::copy::BX)"]["records_applied"] == 90
    assert retag["Retag1 (RX::copy::BX #2)"]["records_applied"] == 80


@pytest.mark.parametrize("newline", ["\n", "\r\n"], ids=["lf", "crlf"])
def test_anchored_patterns_match_either_line_ending(run_fgumi, newline):
    module = run_fgumi(
        {"Down1.txt": DOWNSAMPLE.replace("\n", newline), "Filt1.txt": LEGACY_FILTER.replace("\n", newline)}
    )
    assert module.samples_parsed_by_tool["commands"] == {"Down1", "Filt1"}


def test_other_tools_total_reads_key_value_file_is_ignored_quietly(run_fgumi, caplog):
    # Only the first line is matched by the search pattern, so another tool's key/value file can match it.
    from multiqc.base_module import ModuleNoSamplesFound

    other_tool = "total_reads\t1000\nmapped_reads\t900\n"
    with pytest.raises(ModuleNoSamplesFound):
        run_fgumi({"other.txt": other_tool})
    assert not [r for r in caplog.records if r.levelname == "WARNING" and "other.txt" in r.message]


@pytest.mark.parametrize(
    "layout, shared_files_module, expected",
    [
        pytest.param({"A.clip.txt": CLIP}, None, {"A": "fgbio"}, id="no-evidence-fgbio"),
        pytest.param({"A.clip.txt": CLIP, "A.filter.txt": FILTER}, None, {"A": "fgumi"}, id="fgumi-evidence"),
        pytest.param(
            {"A.clip.txt": CLIP, "A.filter.txt": FILTER, "A.error_rate.txt": FGBIO_ERROR_RATE},
            None,
            {"A": "fgbio"},
            id="mixed-evidence-fgbio",
        ),
        pytest.param(
            {"fgbio/B.clip.txt": CLIP, "fgbio/B.error_rate.txt": FGBIO_ERROR_RATE, "fgumi/A.clip.txt": CLIP},
            None,
            {"A": "fgbio", "B": "fgbio"},
            id="sibling-dirs-without-fgumi-evidence",
        ),
        pytest.param(
            {
                "fgbio/B.clip.txt": CLIP,
                "fgbio/B.error_rate.txt": FGBIO_ERROR_RATE,
                "fgumi/A.clip.txt": CLIP,
                "fgumi/A.filter.txt": FILTER,
            },
            None,
            {"A": "fgumi", "B": "fgbio"},
            id="sibling-dirs-each-keep-their-own",
        ),
        pytest.param({"A.clip.txt": CLIP}, "fgumi", {"A": "fgumi"}, id="config-fgumi"),
        pytest.param({"A.clip.txt": CLIP, "A.filter.txt": FILTER}, "fgbio", {"A": "fgbio"}, id="config-fgbio"),
    ],
)
def test_one_module_reports_each_clipping_metrics_file(tmp_path, monkeypatch, layout, shared_files_module, expected):
    # fgumi clip and fgbio ClipBam metrics are identical; exactly one module may report each file.
    from multiqc import config, report
    from multiqc.base_module import ModuleNoSamplesFound
    from multiqc.modules.fgbio import MultiqcModule as FgbioModule
    from multiqc.modules.fgumi import MultiqcModule as FgumiModule

    config.reset()
    if shared_files_module is not None:
        monkeypatch.setattr(config, "fgumi_config", {"shared_files_module": shared_files_module}, raising=False)
    paths = []
    for name, content in layout.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        paths.append(path)
    report.reset()
    report.analysis_files = paths
    report.search_files(["fgbio", "fgumi"])
    try:
        for module_class in [FgbioModule, FgumiModule]:
            try:
                module_class()
            except ModuleNoSamplesFound:
                pass
        owners = {
            str(path).rsplit("/", 1)[-1].split(".")[0]: module_name
            for module_name, sections in report.data_sources.items()
            for by_sample in sections.values()
            for path in by_sample.values()
            if str(path).endswith(".clip.txt")
        }
        assert owners == expected
    finally:
        config.reset()
