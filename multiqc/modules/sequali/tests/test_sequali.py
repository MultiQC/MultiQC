import json

from multiqc.modules.sequali.sequali import get_insert_size_estimate
from multiqc.utils import testing


def test_insert_size_estimate_ignores_pairs_without_overlap():
    path = testing.data_dir() / "modules/sequali/LTB-A-BC001_S1_L007_R1_001.fastq.gz.json"
    insert_sizes = json.loads(path.read_text())["insert_size_metrics"]["insert_sizes"]

    # 89% of the pairs do not overlap
    assert get_insert_size_estimate(insert_sizes) == 172
