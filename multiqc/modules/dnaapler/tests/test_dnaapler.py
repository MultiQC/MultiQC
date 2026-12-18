from multiqc import report
from multiqc.modules.dnaapler import MultiqcModule
from multiqc.utils import testing


def test_dnaapler():
    report.reset()
    report.analysis_files = [testing.data_dir() / "modules/dnaapler"]
    report.search_files(["dnaapler"])

    module = MultiqcModule()
    assert len(module.sections) == 2
    assert len(report.general_stats_data) > 0
