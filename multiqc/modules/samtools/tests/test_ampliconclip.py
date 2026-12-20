import pytest

from multiqc import config, report
from multiqc.modules.samtools import MultiqcModule
from multiqc.modules.samtools.ampliconclip import ampliconclip_headers
from multiqc.types import ColumnKey, SectionKey
from multiqc.utils import testing


@pytest.fixture(autouse=True)
def reset():
    report.reset()
    config.reset()
    yield
    report.reset()
    config.reset()


def test_general_stats_headers_match_data_keys():
    report.analysis_files = [testing.data_dir() / "modules/samtools/ampliconclip"]
    report.search_files(["samtools"])

    MultiqcModule()

    headers = report.general_stats_headers[SectionKey("samtools")]
    assert set(ampliconclip_headers) <= set(headers)
    (rows,) = report.general_stats_data[SectionKey("samtools")].values()
    assert rows[0].data[ColumnKey("ampliconclip_total_clipped")] == 7
