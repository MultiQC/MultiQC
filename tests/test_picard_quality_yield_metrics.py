from pathlib import Path

import pytest

from multiqc import config, report
from multiqc.plots.violin import ViolinPlot
from multiqc.types import ColumnKey, SampleGroup, SectionKey


def test_quality_yield_metrics(data_dir: Path, tmp_path: Path) -> None:
    source = data_dir / "modules/picard/QualityYieldMetrics/sample.quality_yield_metrics.txt"
    # Reuse the Picard header with an empty sample and a sample with no passing reads.
    header, _ = source.read_text().rstrip().rsplit("\n", 1)
    files = [source]
    for name, counts in {
        "empty": [0] * 11,
        "filtered": [10, 0, 100, 1000, 0, 800, 0, 500, 0, 1100, 0],
    }.items():
        path = tmp_path / f"{name}.txt"
        sample_header = header.replace("sample.bam", f"{name}.bam")
        path.write_text(sample_header + "\n" + "\t".join(map(str, counts)) + "\n")
        files.append(path)

    config.preserve_module_raw_data = True
    report.analysis_files = [str(path) for path in files]
    report.search_files(["picard"])
    module_cls = config.avail_modules["picard"].load()
    module = module_cls(tools=["QualityYieldMetrics"])

    assert module.saved_raw_data is not None
    raw = module.saved_raw_data["multiqc_picard_QualityYieldMetrics"]
    assert set(raw) == {"sample", "empty", "filtered"}
    assert raw["sample"] == {
        "TOTAL_READS": 10000,
        "PF_READS": 9500,
        "READ_LENGTH": 100,
        "TOTAL_BASES": 1000000,
        "PF_BASES": 950000,
        "Q20_BASES": 800000,
        "PF_Q20_BASES": 750000,
        "Q30_BASES": 700000,
        "PF_Q30_BASES": 650000,
        "Q20_EQUIVALENT_YIELD": 1234567,
        "PF_Q20_EQUIVALENT_YIELD": 1212121,
    }

    percentages = {
        "PCT_PF_READS": 95,
        "PCT_PF_BASES": 95,
        "PCT_Q20_BASES": 80,
        "PCT_PF_Q20_BASES": 100 * 750000 / 950000,
        "PCT_Q30_BASES": 70,
        "PCT_PF_Q30_BASES": 100 * 650000 / 950000,
    }
    headers = report.general_stats_headers[SectionKey("picard")]
    assert set(headers) == set(raw["sample"]) | set(percentages)
    assert {key for key, header in headers.items() if not header.get("hidden")} == {
        "TOTAL_READS",
        "PCT_Q30_BASES",
        "PCT_PF_Q30_BASES",
    }
    stats = report.general_stats_data[SectionKey("picard")]
    for key, expected in percentages.items():
        assert stats[SampleGroup("sample")][0].data[ColumnKey(key)] == pytest.approx(expected)
    assert not set(percentages).intersection(stats[SampleGroup("empty")][0].data)
    filtered = stats[SampleGroup("filtered")][0].data
    assert filtered[ColumnKey("PCT_PF_BASES")] == 0
    assert filtered[ColumnKey("PCT_Q30_BASES")] == 50
    assert "PCT_PF_Q20_BASES" not in filtered
    assert "PCT_PF_Q30_BASES" not in filtered

    (section,) = module.sections
    assert section.name == "Quality Yield Metrics"
    assert section.anchor == "picard-quality-yield-metrics"
    assert section.plot_anchor is not None
    plot = report.plot_by_id[section.plot_anchor]
    assert isinstance(plot, ViolinPlot)
    assert plot.show_table_by_default
    (table,) = plot.datasets[0].dt.section_by_id.values()
    assert set(table.column_by_key) == set(headers)
    cells = table.rows_by_sgroup[SampleGroup("sample")][0].data
    assert cells[ColumnKey("TOTAL_READS")].mod == 10000 * config.read_count_multiplier
    assert cells[ColumnKey("TOTAL_BASES")].mod == 1000000 * config.base_count_multiplier
    assert cells[ColumnKey("PF_Q20_EQUIVALENT_YIELD")].mod == 1212121 * config.base_count_multiplier
    assert cells[ColumnKey("PCT_Q30_BASES")].mod == 70
