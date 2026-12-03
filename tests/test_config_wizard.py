"""Tests for scripts/generate_config_wizard.py."""

import keyword
import re
import typing
from pathlib import Path

import yaml

from multiqc import config
from multiqc.utils.config_schema import MultiQCConfig
from multiqc.utils.util_functions import is_union

REPO_ROOT = Path(__file__).parent.parent
CONFIG_DEFAULTS = REPO_ROOT / "multiqc" / "config_defaults.yaml"
CONFIG_PY = REPO_ROOT / "multiqc" / "config.py"

# Top-level annotated names in multiqc/config.py that are runtime / derived
# state, not user-settable YAML keys. The schema regression test below uses
# this to skip non-config attributes. Add new runtime fields here; add new
# user-facing fields to the schema itself.
RUNTIME_CONFIG_ATTRS = {
    "analysis_dir",
    "avail_modules",
    "avail_templates",
    "data_dir",
    "explicit_user_config_files",
    "filename",
    "kwargs",
    "loaded_user_files",
    "modules_dir",
    "nondefault_config",
    "output_dir",
    "output_fn",
    "plots_dir",
    "working_dir",
}


def test_every_field_has_a_section():
    """Every MultiQCConfig field must declare a section via cfg(..., section=...).

    Section tags drive both the config docs grouping and the wizard sidebar.
    A field with no section would be silently dropped from both, so the
    generator scripts refuse to build until one is set. Add the section to the
    Field via cfg() in `multiqc/utils/config_schema.py`.
    """
    properties = MultiQCConfig.model_json_schema()["properties"]
    untagged = sorted(name for name, prop in properties.items() if "section" not in prop)
    assert not untagged, (
        f"Config properties with no section tag: {untagged}. "
        f'Wrap each Field with cfg(..., section="...") in multiqc/utils/config_schema.py.'
    )


def test_group_contiguity():
    """Within a section, fields belonging to the same group must be contiguous.

    The docs and wizard generators iterate the schema in source order and emit
    one group heading the first time they see a group key. A non-contiguous
    group (eg. Logo, Template, Logo again) would emit the Logo heading twice
    and split the fields between them. Reordering the affected fields inside
    the `with section("..."):` block in `multiqc/utils/config_schema.py` is
    the fix.
    """
    properties = MultiQCConfig.model_json_schema()["properties"]
    seen = set()
    current = None
    for name, prop in properties.items():
        if prop.get("section") is None:
            continue
        key = (prop["section"], prop.get("group"))
        if key != current:
            assert key not in seen, (
                f"Field '{name}' reopens (section={key[0]!r}, group={key[1]!r}). "
                "Group members must be contiguous in source order; reorder the "
                "fields inside the with section('...') block in "
                "multiqc/utils/config_schema.py."
            )
            if current is not None:
                seen.add(current)
            current = key


def test_every_field_has_a_group():
    """Every MultiQCConfig field must declare a group via cfg(..., group=...).

    Groups give the docs and wizard a consistent two-level hierarchy. A field
    with no group looks visually orphaned next to grouped siblings, so cfg()
    refuses to build a Field without one — this test exists as a tripwire if
    anyone bypasses cfg() and writes a raw Field.
    """
    properties = MultiQCConfig.model_json_schema()["properties"]
    missing = sorted(name for name, prop in properties.items() if "group" not in prop)
    assert not missing, (
        f"Config properties with no group tag: {missing}. "
        f'Wrap each Field with cfg(..., group="...") inside a `with group("..."):` block '
        f"in multiqc/utils/config_schema.py."
    )


def test_group_requires_section():
    """`group()` without `section()` raises at import time, but this test
    documents the invariant in case someone tags a Field directly.
    """
    properties = MultiQCConfig.model_json_schema()["properties"]
    for name, prop in properties.items():
        if "group" in prop:
            assert "section" in prop, f"{name}: 'group' tag without 'section'."


def test_config_py_annotations_are_in_schema():
    """Every user-facing annotation in multiqc/config.py must have a matching
    schema field. Without this guard a real-world YAML config (eg. from a
    pipeline) flags valid options as "unknown" in the wizard's Validate view
    and Pydantic can't validate them at config-load time. Add runtime-only
    fields (derived paths, entry-point lookups, internal state) to
    ``RUNTIME_CONFIG_ATTRS`` in this file rather than to the schema.
    """
    attrs = set()
    with open(CONFIG_PY) as f:
        for line in f:
            m = re.match(r"^([a-zA-Z][a-zA-Z0-9_]*)\s*:\s", line)
            if m and not keyword.iskeyword(m.group(1)):
                attrs.add(m.group(1))
    schema_props = set(MultiQCConfig.model_json_schema()["properties"])
    user_facing = attrs - RUNTIME_CONFIG_ATTRS
    missing = sorted(user_facing - schema_props)
    assert not missing, (
        f"multiqc/config.py annotates these user-facing keys that are missing from MultiQCConfig: {missing}. "
        f"Add a Field for each in multiqc/utils/config_schema.py, "
        f"or — if it's runtime-only — list it in RUNTIME_CONFIG_ATTRS in this test."
    )


def test_runtime_config_attrs_still_exist():
    """Stale names in RUNTIME_CONFIG_ATTRS hide drift from config.py: if a
    runtime attribute is renamed or removed there, this test forces the
    allow-list to follow suit.
    """
    attrs = set()
    with open(CONFIG_PY) as f:
        for line in f:
            m = re.match(r"^([a-zA-Z][a-zA-Z0-9_]*)\s*:\s", line)
            if m and not keyword.iskeyword(m.group(1)):
                attrs.add(m.group(1))
    stale = sorted(RUNTIME_CONFIG_ATTRS - attrs)
    assert not stale, (
        f"RUNTIME_CONFIG_ATTRS references names no longer in multiqc/config.py: {stale}. "
        f"Remove them from the set in tests/test_config_wizard.py."
    )


def _unwrap_optional(t):
    """Return the inner type of an ``Optional[X]``; otherwise return ``t``."""
    if is_union(t):
        non_null = [a for a in typing.get_args(t) if a is not type(None)]
        if len(non_null) == 1:
            return non_null[0]
    return t


def _type_kind(t):
    """Coarse classification used to compare annotations across config.py and
    the schema.

    Bare primitives (``str`` / ``int`` / ``float`` / ``bool``) collapse to
    their name; container types collapse to their origin; ``Union`` and
    ``Literal`` are treated as the same kind so a looser ``Union[str, bool]``
    in ``config.py`` matches a tighter ``Literal[...]`` in the schema.
    Anything else falls into ``other``.
    """
    t = _unwrap_optional(t)
    # `or t` so a bare `dict` classifies the same as a parameterised `dict[str, Any]`
    origin = typing.get_origin(t) or t
    if is_union(t) or origin is typing.Literal:
        return "union-or-literal"
    if origin is list:
        return "list"
    if origin is dict:
        return "dict"
    if origin is tuple:
        return "tuple"
    if t is str:
        return "str"
    if t is int:
        return "int"
    if t is float:
        return "float"
    if t is bool:
        return "bool"
    return "other"


def test_config_py_types_match_schema():
    """The type annotation on each user-facing field in ``multiqc/config.py``
    must agree with the schema's annotation on the matching ``MultiQCConfig``
    field. Catches drift like ``Optional[str]`` in the schema while
    ``config.py`` carries ``Optional[Dict[str, Any]]`` (or vice versa) — the
    sort of thing that means a user pasting a valid YAML config gets a
    runtime crash because the schema lets it through but the runtime can't
    use it.

    Comparison is intentionally coarse: ``Optional[T]`` strips to ``T``, and
    ``Union``/``Literal`` count as the same kind (so a looser ``Union[str,
    bool]`` in ``config.py`` can sit alongside a tighter ``Literal[...]`` in
    the schema). What gets flagged is shape-level disagreement —
    ``str`` vs ``int``, ``str`` vs ``Dict``, ``float`` vs ``int``, etc.
    """
    import multiqc.config as cfg_mod

    config_hints = typing.get_type_hints(cfg_mod)
    schema_fields = MultiQCConfig.model_fields
    mismatches = []
    for name, ann in config_hints.items():
        if name in RUNTIME_CONFIG_ATTRS:
            continue
        if name not in schema_fields:
            continue  # missing-from-schema is caught by the test above
        ck = _type_kind(ann)
        sk = _type_kind(schema_fields[name].annotation)
        if ck != sk:
            mismatches.append(f"{name}: config.py={ck}, schema={sk}")
    assert not mismatches, (
        "Type drift between multiqc/config.py and MultiQCConfig:\n  "
        + "\n  ".join(mismatches)
        + "\nAlign the annotation on both sides (usually the schema is correct)."
    )


def test_config_defaults_keys_are_in_schema():
    """Every key in config_defaults.yaml must have a matching field in MultiQCConfig.

    Without this guard, a developer can add a config option (with a default in the
    YAML and a typed attribute in multiqc/config.py) but forget to surface it in
    the schema, leaving it undocumented and absent from the wizard.
    """
    with open(CONFIG_DEFAULTS) as f:
        defaults = yaml.safe_load(f) or {}
    schema_props = set(MultiQCConfig.model_json_schema()["properties"])
    missing = sorted(set(defaults) - schema_props)
    assert not missing, (
        f"Config defaults present in config_defaults.yaml but missing from MultiQCConfig: {missing}. "
        f"Add a Field for each to multiqc/utils/config_schema.py."
    )


def test_update_config_resolves_plotting_engine_from_template():
    """`update_config` resolves `config.plotting_engine` from the selected template,
    walking its `template_parent` chain so children inherit their parent's engine.
    The `default` template renders ECharts; the `plotly` template and the Plotly-based
    templates (`original` and its children, `disco`) render Plotly. This resolution must
    happen before plot serialization, in `update_config.py` (not `write_results.py`,
    which runs after)."""
    from multiqc.core.update_config import ClConfig, update_config

    expected = {
        "default": "echarts",  # default renders ECharts
        "plotly": "plotly",  # explicit Plotly template
        "disco": "plotly",  # child of `plotly`
        "simple": "echarts",  # flat/static output via ECharts SSR (also used by --pdf)
        "sections": "plotly",  # child of `original`
    }
    for template, engine in expected.items():
        update_config(cfg=ClConfig(template=template))
        assert config.plotting_engine == engine, (
            f"template {template!r} resolved to engine {config.plotting_engine!r}, expected {engine!r}"
        )
