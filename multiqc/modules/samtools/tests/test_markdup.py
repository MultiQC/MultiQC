from pathlib import Path

import pytest

from multiqc import config, report
from multiqc.modules.samtools import MultiqcModule


def test_markdup_txt_command_with_colons(tmp_path: Path) -> None:
    """The text stats file starts with the full command line, which can contain colons
    (a URL input or a --barcode-rgx / --read-coords regex). The line must still be read
    as a single "KEY: value" pair and the rest of the stats must be parsed."""
    report.reset()
    config.reset()
    try:
        command = (
            "samtools markdup -s -f sample.markdup.txt -d 2500 "
            "--barcode-rgx [0-9A-Za-z]+:[0-9]+:[0-9A-Za-z]+:[0-9]+:[0-9]+:[0-9]+:[0-9]+:([!-?A-~]+) "
            "s3://bucket/sample.sorted.bam sample.markdup.bam"
        )
        (tmp_path / "sample.markdup.txt").write_text(
            f"COMMAND: {command}\n"
            "READ: 1000\n"
            "WRITTEN: 1000\n"
            "EXCLUDED: 10\n"
            "EXAMINED: 990\n"
            "PAIRED: 900\n"
            "SINGLE: 90\n"
            "DUPLICATE PAIR: 300\n"
            "DUPLICATE SINGLE: 30\n"
            "DUPLICATE PAIR OPTICAL: 100\n"
            "DUPLICATE SINGLE OPTICAL: 5\n"
            "DUPLICATE NON PRIMARY: 0\n"
            "DUPLICATE NON PRIMARY OPTICAL: 0\n"
            "DUPLICATE PRIMARY TOTAL: 330\n"
            "DUPLICATE TOTAL: 330\n"
            "ESTIMATED_LIBRARY_SIZE: 1200\n"
        )
        config.preserve_module_raw_data = True
        report.analysis_files = [tmp_path]
        report.search_files(["samtools"])

        m = MultiqcModule()

        assert m.saved_raw_data is not None
        markdup_data = m.saved_raw_data["multiqc_samtools_markdup"]
        assert len(markdup_data) == 1
        stats = next(iter(markdup_data.values()))
        assert stats["paired"] == 900
        assert stats["duplicate_total"] == 330
        assert stats["estimated_library_size"] == 1200
        assert stats["optical_duplicate_distance"] == 2500
        assert stats["duplicate_fraction"] == pytest.approx(330 / 990)
    finally:
        report.reset()
        config.reset()
