import importlib.util
from pathlib import Path

import yaml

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


def patterns_with(**changes) -> str:
    patterns = yaml.safe_load(select_pr_tests.SEARCH_PATTERNS.read_text())
    for key, value in changes.items():
        if value is None:
            del patterns[key]
        else:
            patterns[key] = value
    return yaml.safe_dump(patterns)


def test_search_patterns_select_the_changed_modules():
    paths, k = select(["multiqc/search_patterns.yaml"], patterns_with(**{"fastqc/zip": {"fn": "*.zip"}}))
    assert paths == ["multiqc/modules/fastqc", "tests/test_modules_run.py", "tests/test_search_files.py"]
    assert k == ""
    # A new module's key is missing from the base branch
    paths, _ = select(["multiqc/search_patterns.yaml"], patterns_with(fastp=None))
    assert "multiqc/modules/fastp" in paths


def test_search_patterns_run_everything_without_a_base_or_for_core_keys():
    assert select(["multiqc/search_patterns.yaml"]) is None
    assert select(["multiqc/search_patterns.yaml"], patterns_with(multiqc_data={"fn": "*.x"})) is None
