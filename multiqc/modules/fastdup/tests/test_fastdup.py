import pytest

from multiqc import config, report, validation
from multiqc.modules.fastdup import MultiqcModule
from multiqc.utils import testing


@pytest.fixture(autouse=True)
def reset():
    config.reset()
    report.reset()
    validation.reset()
    yield
    report.reset()
    config.reset()
    validation.reset()


@pytest.fixture
def example():
    return (testing.data_dir() / "modules/fastdup/issue-3621.stats.txt").read_text()


def run_module(tmp_path, contents):
    path = tmp_path / "stats.txt"
    path.write_text(contents)
    report.analysis_files = [path]
    report.search_files(["fastdup"])
    return MultiqcModule()


@pytest.mark.parametrize(
    "command,expected",
    [
        ("fastdup --input /data/alpha.bam --metrics stats.txt", "alpha"),
        ("/usr/local/bin/fastdup --input /data/beta.bam --metrics stats.txt", "beta"),
        ("/home/user/bio tools/fastdup --input /data/install.bam --metrics stats.txt", "install"),
        ("C:\\bin\\FastDup.exe --input C:\\data\\gamma.bam --metrics stats.txt", "gamma"),
        ('fastdup --input "/data/my sample.bam" --metrics stats.txt', "my sample"),
        ("fastdup --input /data/my sample.bam --metrics stats.txt", "stats"),
        ("fastdup --metrics stats.txt --input /data/last.bam", "last"),
        ("fastdup --input=/data/equal.bam --metrics stats.txt", "equal"),
    ],
)
def test_sample_names(tmp_path, example, command, expected):
    contents = example.replace(example.splitlines()[1], f"# {command}")
    module = run_module(tmp_path, contents)
    assert list(module.metrics) == [expected]


def test_optical_duplicates_are_not_double_counted(tmp_path, example):
    module = run_module(tmp_path, example.replace("\t18213\t0\t", "\t18213\t101\t"))
    plot = report.plot_by_id["fastdup_duplication"].model_dump()
    counts = {category["name"]: category["data"][0] for category in plot["datasets"][0]["cats"]}
    assert counts == {
        "Unique paired reads": 63016,
        "Unique unpaired reads": 34,
        "Optical duplicate paired reads": 202,
        "Other duplicate paired reads": 36224,
        "Duplicate unpaired reads": 135,
        "Unmapped reads": 169,
    }
    assert sum(counts.values()) == 99780
    assert module.metrics["in_test"]["READ_PAIR_DUPLICATES"] == 18213
    assert module.metrics["in_test"]["READ_PAIR_OPTICAL_DUPLICATES"] == 101
