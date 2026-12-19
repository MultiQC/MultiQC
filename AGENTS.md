# AGENTS.md

Guidance for AI coding agents working in this repository.

## IMPORTANT

Never push to main. When asked to add a change or open a PR, check the
current branch first; if it's `main`, create a new branch and push to that.

Do NOT create a `Pipfile` — this project uses `pyproject.toml`.

## Style and conventions

- Python 3.10+. Use f-strings and other modern Python 3 syntax. Do not use
  `__future__` imports or `OrderedDict`.
- Double quotes for strings.
- No shebang lines on Python files unless under `scripts/`.
- Type hints are used extensively; mypy enforces.
- Code formatting is enforced with ruff.
- Helpers for distinct parts of the report — one method per section, one
  for parsing, one for general stats — are encouraged. They make
  `__init__` readable as a high-level outline. What to avoid is trivial
  wrappers: a helper that wraps one or two lines, just renames a
  one-liner, or is called once with no logical separation. Ask whether
  the function name is more meaningful than the code it hides; if not,
  inline it.
- Crash loudly on unexpected data. When parsing output from known
  bioinformatics tools, don't silently default known fields to empty
  dicts or zero values — that hides real format breakage behind a
  fake-looking report. Access documented fields directly
  (`parsed["total_reads"]`), not via `.get(key, 0)`. Catching a parse
  error to raise a friendlier message with the file path is fine;
  silently producing fake data is not. Reserve `.get(default)` for
  genuinely optional fields.
- Never use em-dashes (—) in any user-facing text: module descriptions,
  section titles, plot help text, docstrings, PR descriptions, commit
  messages. Use commas, semicolons, parentheses, or split into two
  sentences.
- Documentation examples in generic docs (e.g.
  `docs/markdown/development/modules.md`) should be tool-agnostic. Use
  placeholder names like `toolname` rather than referencing the specific
  module that motivated the example.

## Module rules (mandatory)

When writing modules, the following are mandatory:

- Raise `ModuleNoSamplesFound` when no samples are found. **Do not raise
  `UserWarning`**.
- Call `self.add_software_version()` even if version is unknown — it's
  required by linting.
- Pass `license` and `license_url` to `super().__init__()` — like `doi`
  they are optional arguments, but CI linting checks that both are
  present. Use the tool's software license (e.g. `license="MIT License"`),
  or `None` with a code comment if the license is unknown or the tool is
  proprietary.
- Call `self.write_data_file()` at the **very end** of the module, after
  all sections are added.
- Register the module via the entry point in `pyproject.toml`.
- Put module documentation in the module class docstring; do not add
  separate markdown files or module-level docstrings.
- The module's `info` field must start with a capital letter.
- Escape anything parsed from tool output before putting it in HTML:
  sample names, filenames, versions and parsed values all end up in a
  shared report, so `from html import escape` around every interpolation
  into section `content`, `description` or a `format` callable. Table cell
  values and sample names are escaped centrally, but a callable `format`
  may return HTML and so owns its own escaping.

For full module guidance, see the `implementing-new-modules` skill in
`.claude/skills/`.

## Testing

The [MultiQC/test-data](https://github.com/MultiQC/test-data) repo is the
main test suite. `tests/test_modules_run.py` runs every module with
`--strict` on its folder in test-data, so a file added there is a test.

- New module or module bug fix: add real tool output with the edge case
  to test-data. That file is the regression test. Before adding or
  changing files there, read test-data's `AGENTS.md` (`test-data/AGENTS.md`
  in a local clone, or
  https://github.com/MultiQC/test-data/blob/main/AGENTS.md). It covers
  folder layout, the provenance README each folder needs, file rules and
  merge order.
- Run the module over it with
  `MULTIQC_TEST_DATA_DIR=<test-data clone> pytest tests/test_modules_run.py -k <module_id>`.
  A new module must be installed first (`uv sync`): the test lists modules
  from installed entry points, so otherwise it selects nothing and looks
  like a pass.
- Write a pytest only for what a module run on test-data can't check:
  - pure functions with tricky logic (parsing helpers, calculations);
  - exact values that a fix corrected, asserted on a test-data file read
    via `data_dir()` (don't copy the file into the repo);
  - core behaviour: plots, tables, config options, sample renaming,
    parquet reruns, templates.
- Don't add tests that run a module on its test-data folder only to check
  that sections exist, repeat the sample-ignore check, copy example files
  into the repo as fixtures, build synthetic tool output where a real file
  could go in test-data, or parametrize long lists of malformed input.
  At most one focused test per bug, and only when the rules above call
  for it.
- Module tests go in `multiqc/modules/<module_id>/tests/` (with an
  `__init__.py`); core tests go in `tests/`. Module test directories are
  excluded from the built package. `tests/conftest.py` does not apply
  there: use `multiqc.utils.testing.data_dir()` for the test-data path and
  `monkeypatch` for config. Leave existing module tests in `tests/` where
  they are.

## Architecture

**Entry point**: `multiqc/__main__.py` and `multiqc/multiqc.py`. The
`run()` function orchestrates execution: CLI parsing, config loading,
module execution, report writing.

**Config**: `multiqc/config.py` loads defaults from
`multiqc/config_defaults.yaml` and supports user configs and `MULTIQC_*`
env vars.

**Modules**: `multiqc/modules/<toolname>/`. Each module inherits from
`BaseMultiqcModule` (`multiqc/base_module.py`). Modules are
auto-discovered via entry points in `pyproject.toml`. Search patterns
live in `multiqc/search_patterns.yaml`.

**Plots**: `multiqc/plots/` — bar graphs, line graphs, scatter,
heatmaps, tables, etc. Interactive plots use Plotly; flat plots are
also supported.

**Report**: `multiqc/report.py` collects module outputs and renders via
Jinja2 templates in `multiqc/templates/` (default, simple, sections,
gathered, original, geo, disco).

**Data flow**:

1. `multiqc/core/file_search.py` scans for recognised log files.
2. `multiqc/core/exec_modules.py` runs modules against found files.
3. Modules parse and emit data.
4. `multiqc/core/write_results.py` assembles the final report.

**AI features** (optional): `multiqc/core/ai.py`. Multi-provider
(OpenAI, Anthropic, AWS Bedrock), config via `ai_*` options. Supports
sample name anonymisation.

**Frontend**: JavaScript, jQuery and Bootstrap 3. Plotly figures are
dumped to JSON, compressed, embedded in the portable HTML report and
rendered with Plotly-JS. All assets are embedded, so npm can't be used
and new JS libraries should be avoided to keep reports small. Only
`multiqc/templates/default` matters here: its `assets/` holds the JS
(plot loading, toolbox for highlighting/hiding/renaming samples) and
`default_multiqc.css` holds all CSS.

Other notable paths:

- `multiqc/modules/` also contains three special-case modules:
  `software_versions`, `profile_runtime`, and `custom_content` (user
  sections and plots from configs or TSV/CSV files).
- `multiqc/interactive.py` — helpers for building reports interactively,
  e.g. in Jupyter.
- `multiqc/validation.py` — Pydantic validation of plot configs and
  custom content.
- `docs/markdown/modules` and `docs/markdown/modules.mdx` are generated
  from module class docstrings by `scripts/make_module_docs.py`; don't
  edit them by hand.

## Adding a config option

1. Add a typed global in `multiqc/config.py` and its default in
   `multiqc/config_defaults.yaml`; add it to `MultiQCConfig` in
   `multiqc/utils/config_schema.py`.
2. If it needs a CLI flag: add a `@click.option` in `multiqc/multiqc.py`,
   put it in a group in `rich_click.OPTION_GROUPS`, add a field to
   `ClConfig` in `multiqc/core/update_config.py`, and copy it onto
   `config` in `update_config()` there.
3. If the browser needs it, expose it as a JS variable in
   `multiqc/templates/default/head.html` (Jinja has `config` and
   `report` in scope).

## Key files

- `multiqc/config_defaults.yaml` — default configuration values
- `multiqc/utils/config_schema.py` — Pydantic `MultiQCConfig` model: source
  of truth for option types, descriptions, examples, and Literal enums.
  Driven into `docs/markdown/config_schema.md`,
  `multiqc/utils/config_schema.json`, and the wizard HTML by scripts in
  `scripts/`. `tests/test_config_wizard.py` catches drift.
- `scripts/wizard_template.html` — config wizard source. Loads
  js-yaml, highlight.js, ajv, and monaco-editor from cdnjs with SRI
  `integrity` hashes. When updating these, bump the version in both the
  `src`/`paths` URLs and the matching `integrity` hash (get the hash from
  `https://api.cdnjs.com/libraries/<lib>/<ver>?fields=sri` and verify it
  against the served file), then regenerate with
  `python scripts/generate_config_wizard.py`. See
  `scripts/CONFIG_WIZARD_README.md`.
- `multiqc/search_patterns.yaml` — file-pattern matching for every module
- `multiqc/base_module.py` — `BaseMultiqcModule` parent class
- `pyproject.toml` — package config and module entry points
- `multiqc/plots/` — plot classes
- `multiqc/core/` — file search, module execution, write results

## Development commands

```bash
# Tests (need test-data; or set MULTIQC_TEST_DATA_DIR to another clone)
git clone https://github.com/MultiQC/test-data
pytest -vv --cov=multiqc --cov-report=xml          # full suite
pytest -vv -n 4 --cov=multiqc --cov-report=xml     # parallel
pytest tests/test_modules_run.py -k fastqc -v      # one module on test-data
pytest multiqc/modules/fastqc -v                   # one module's own tests

# Lint / type-check
prek run --all-files
ruff check multiqc/
mypy multiqc
mypy tests
python .github/workflows/code_checks.py            # custom checks

# Install for development
pip install -e '.[dev]'

# Run multiqc
multiqc .                                          # all modules
multiqc . --module fastqc --module samtools        # specific
multiqc . --config custom_config.yaml              # custom config
```
