"""Choose which tests a PR needs, from its changed file paths on stdin.

When every change is inside module folders (or docs), prints `paths=` and `k=` lines for
$GITHUB_OUTPUT. Prints nothing when the full suite must run.
"""

import re
import sys
from pathlib import Path

MODULES_DIR = Path(__file__).resolve().parent.parent / "multiqc" / "modules"
IGNORED = re.compile(r"docs/|[^/]+\.md$")


def select(changed: list[str]) -> tuple[list[str], str] | None:
    modules: set[str] = set()
    all_module_runs = False
    for f in changed:
        if m := re.match(r"multiqc/modules/([^/]+)/", f):
            modules.add(m[1])
        elif f == "multiqc/search_patterns.yaml":
            # Which module's patterns changed isn't cheap to tell, so run every module on its test data
            all_module_runs = True
        elif not IGNORED.match(f):
            return None

    modules = {m for m in modules if (MODULES_DIR / m).is_dir()}
    if not modules and not all_module_runs:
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
    return paths, "" if all_module_runs else " or ".join(sorted(modules))


if __name__ == "__main__":
    selected = select(sys.stdin.read().split())
    if selected:
        print(f"paths={' '.join(selected[0])}")
        print(f"k={selected[1]}")
