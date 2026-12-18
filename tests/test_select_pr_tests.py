import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "select_pr_tests", Path(__file__).parent.parent / "scripts" / "select_pr_tests.py"
)
assert spec and spec.loader
select_pr_tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(select_pr_tests)
select = select_pr_tests.select


def test_module_only_change():
    assert select(["multiqc/modules/fastqc/fastqc.py", "docs/foo.md", "CHANGELOG.md"]) == (
        ["multiqc/modules/fastqc", "tests/test_modules_run.py"],
        "fastqc",
    )


def test_core_change_runs_everything():
    assert select(["multiqc/modules/fastqc/fastqc.py", "multiqc/plots/bargraph.py"]) is None
    assert select(["pyproject.toml"]) is None


def test_modules_that_import_the_changed_one_are_included():
    paths, k = select(["multiqc/modules/picard/picard.py"])
    assert "multiqc/modules/biobambam2" in paths
    assert k == "biobambam2 or picard"


def test_search_patterns_run_all_modules():
    assert select(["multiqc/search_patterns.yaml"]) == (["tests/test_modules_run.py"], "")
    paths, k = select(["multiqc/search_patterns.yaml", "multiqc/modules/fastqc/fastqc.py"])
    assert paths == ["multiqc/modules/fastqc", "tests/test_modules_run.py"]
    assert k == ""
