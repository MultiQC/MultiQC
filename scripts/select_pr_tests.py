"""Choose which tests a PR needs, from its changed file paths on stdin.

When every change is inside module folders (or docs), prints `paths=` and `k=` lines for
$GITHUB_OUTPUT. Prints nothing when the full suite must run.

A changed search_patterns.yaml is compared with the base branch's copy, read from the file
named by $BASE_SEARCH_PATTERNS.
"""

import os
import re
import sys
from pathlib import Path

import yaml

MODULES_DIR = Path(__file__).resolve().parent.parent / "multiqc" / "modules"
SEARCH_PATTERNS = MODULES_DIR.parent / "search_patterns.yaml"
IGNORED = re.compile(r"docs/|[^/]+\.md$")


def pattern_modules(base_patterns: str) -> set[str]:
    base = yaml.safe_load(base_patterns)
    head = yaml.safe_load(SEARCH_PATTERNS.read_text())
    return {key.split("/")[0] for key in base.keys() | head.keys() if base.get(key) != head.get(key)}


def select(changed: list[str], base_patterns: str | None = None) -> tuple[list[str], str] | None:
    modules: set[str] = set()
    patterns_changed = False
    for f in changed:
        if m := re.match(r"multiqc/modules/([^/]+)/", f):
            modules.add(m[1])
        elif f == "multiqc/search_patterns.yaml" and base_patterns is not None:
            patterns = pattern_modules(base_patterns)
            # Keys such as multiqc_data belong to core, not to a module folder
            if any(not (MODULES_DIR / m).is_dir() for m in patterns):
                return None
            modules |= patterns
            patterns_changed = True
        elif not IGNORED.match(f):
            return None

    modules = {m for m in modules if (MODULES_DIR / m).is_dir()}
    if not modules and not patterns_changed:
        return None

    # Some modules import parsers from other modules
    sources = {d.name: " ".join(p.read_text() for p in d.rglob("*.py")) for d in MODULES_DIR.iterdir() if d.is_dir()}
    while modules:
        imports = re.compile(rf"multiqc\.modules\.({'|'.join(modules)})\b|from \.\.({'|'.join(modules)})\b")
        dependents = {name for name, src in sources.items() if name not in modules and imports.search(src)}
        if not dependents:
            break
        modules |= dependents

    paths = [f"multiqc/modules/{m}" for m in sorted(modules)] + ["tests/test_modules_run.py"]
    if patterns_changed:
        # A new pattern can also pick up another module's files, so run every module on its test data
        return paths + ["tests/test_search_files.py"], ""
    return paths, " or ".join(sorted(modules))


if __name__ == "__main__":
    base_file = os.environ.get("BASE_SEARCH_PATTERNS")
    selected = select(sys.stdin.read().split(), Path(base_file).read_text() if base_file else None)
    if selected:
        print(f"paths={' '.join(selected[0])}")
        print(f"k={selected[1]}")
