import pytest

from multiqc import config, report
from multiqc.modules.quast import MultiqcModule

REPORT = """Assembly\tgood\tdash
# contigs\t2\t2
N50\t900\t900
# mismatches per 100 kbp\t1000.00\t-
# indels per 100 kbp\t500.00\t0.00
"""


@pytest.fixture(autouse=True)
def reset():
    config.reset()
    report.reset()
    yield
    config.reset()
    report.reset()


def test_ani_skipped_when_rate_is_dash(tmp_path):
    path = tmp_path / "report.tsv"
    path.write_text(REPORT)
    report.analysis_files = [path]
    report.search_files(["quast"])

    m = MultiqcModule()

    assert m.quast_data["good"]["ANI (%)"] == pytest.approx(98.5)
    assert "ANI (%)" not in m.quast_data["dash"]
    assert m.quast_data["dash"]["# mismatches per 100 kbp"] == "-"


GENES_REPORT = """Assembly\tgood\tdash
# contigs\t2\t2
N50\t900\t900
# predicted genes (>= 300 bp)\t100 + 5 part\t-
# predicted genes (>= 1500 bp)\t40 + 2 part\t-
"""


def test_predicted_genes_dash_does_not_crash(tmp_path):
    path = tmp_path / "report.tsv"
    path.write_text(GENES_REPORT)
    report.analysis_files = [path]
    report.search_files(["quast"])

    m = MultiqcModule()

    assert m.quast_data["dash"]["# predicted genes (>= 300 bp)"] == "-"
    assert m.quast_data["good"]["# predicted genes (>= 300 bp)"] == 100.0
