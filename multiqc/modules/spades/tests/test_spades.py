from multiqc.reports import report


def test_spades_parsing(tmp_path):
    sample_dir = tmp_path / "2194826"
    sample_dir.mkdir()

    spades_log = sample_dir / "spades.log"
    spades_log.write_text(
        "Command line: /SPAdes-4.3.0-Linux/bin/spades.py --isolate -o out\n"
        "  SPAdes version: 4.3.0\n"
        "  Isolate mode\n"
        "===== K21 started.\n"
        "After simplification:\n"
        "    Average coverage = 4.66948\n"
        "    Total length = 2746543\n"
        "    Edges: 17860\n"
        "===== K21 finished.\n"
        "===== K33 started.\n"
        "After simplification:\n"
        "    Average coverage = 4.17931\n"
        "    Total length = 2579467\n"
        "    Edges: 15808\n"
        "===== K33 finished.\n"
        "======= SPAdes pipeline finished WITH WARNINGS!\n"
        "=== Error correction and assembling warnings:\n"
        " * 0:00:03.942     7M / 141M  WARN    General                 (kmer_coverage_model.cpp   : 219)   Too many erroneous kmers, the estimates might be unreliable\n"
        " * 0:00:05.176    26M / 219M  WARN    General                 (pair_info_count.cpp       : 203)   Estimated mean insert size 137.98 is very small compared to read length 151\n"
        "======= Warnings saved to /tmp/warnings.log\n",
        encoding="utf-8",
    )

    report.reset()
    report.search([str(tmp_path)])
    modules = [m for m in report.modules if m.anchor == "spades"]
    assert len(modules) == 1
    mod = modules[0]
    assert "2194826" in mod.saved_raw_data["multiqc_spades"]
    assert mod.saved_raw_data["multiqc_spades"]["2194826"]["warnings"] == 2
    assert mod.saved_raw_data["multiqc_spades"]["2194826"]["final_length"] == 2579467.0