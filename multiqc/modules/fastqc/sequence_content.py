import json
from collections.abc import Callable
from html import escape
from html.parser import HTMLParser
from pathlib import Path
from typing import Any

from multiqc import report
from multiqc.base_module import BaseMultiqcModule
from multiqc.utils.material_icons import get_material_icon

# Only these installed assets can be restored, never paths supplied by a report.
ASSETS_DIR = Path(__file__).parent / "assets"
CSS = {"assets/css/multiqc_fastqc.css": str(ASSETS_DIR / "css" / "multiqc_fastqc.css")}
JS = {"assets/js/multiqc_fastqc.js": str(ASSETS_DIR / "js" / "multiqc_fastqc.js")}


def sequence_content_html(module_anchor: str, plot_anchor: str, data_by_sample: dict) -> str:
    """Render one heatmap container and its sample data."""
    # A sample name containing </script> must remain JSON, not become HTML.
    dump = json.dumps([module_anchor, data_by_sample]).replace("<", "\\u003c")
    return f"""<div id="fastqc_per_base_sequence_content_plot_div">
            <div class="alert alert-info">
               {get_material_icon("mdi:hand-pointing-up", 16)}
               Click a sample row to see a line plot for that dataset.
            </div>
            <h5><span class="s_name text-primary">Rollover for sample name</span></h5>
            <div class="fastqc_seq_heatmap_key">
                Position: <span id="fastqc_seq_heatmap_key_pos">-</span>
                <div><span id="fastqc_seq_heatmap_key_t"> %T: <span>-</span></span></div>
                <div><span id="fastqc_seq_heatmap_key_c"> %C: <span>-</span></span></div>
                <div><span id="fastqc_seq_heatmap_key_a"> %A: <span>-</span></span></div>
                <div><span id="fastqc_seq_heatmap_key_g"> %G: <span>-</span></span></div>
            </div>
            <div id="fastqc_seq_heatmap_div" class="fastqc-overlay-plot">
                <div id="{escape(plot_anchor, quote=True)}" class="fastqc_per_base_sequence_content_plot hc-plot has-custom-export">
                    <canvas id="fastqc_seq_heatmap" height="100%" width="800px" style="width:100%;"></canvas>
                </div>
            </div>
            <div class="clearfix"></div>
        </div>
        <script type="application/json" class="fastqc_seq_content">{dump}</script>
        """


class _SequenceContentParser(HTMLParser):
    """Read the JSON payload used by both current and older FastQC reports."""

    def reset(self) -> None:
        super().reset()
        self.payloads: list[Any] = []
        self.plot_anchor: str | None = None
        self._json: list[str] | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]):
        attributes = dict(attrs)
        classes = (attributes.get("class") or "").split()
        if tag == "script" and attributes.get("type") == "application/json" and "fastqc_seq_content" in classes:
            self._json = []
        elif tag == "div" and "fastqc_per_base_sequence_content_plot" in classes and self.plot_anchor is None:
            self.plot_anchor = attributes.get("id")

    def handle_data(self, data: str):
        if self._json is not None:
            self._json.append(data)

    def handle_endtag(self, tag: str):
        if tag == "script" and self._json is not None:
            self.payloads.append(json.loads("".join(self._json)))
            self._json = None


def _is_sequence_content(content: str) -> bool:
    # DRAGEN-FastQC reuses the script class but has its own container id and JS.
    return 'id="fastqc_per_base_sequence_content_plot_div"' in content and "fastqc_seq_content" in content


def restore_sequence_content(
    module: BaseMultiqcModule,
    previous: BaseMultiqcModule | None = None,
    *,
    rename_sample: Callable[[str], str] | None = None,
) -> None:
    """Restore FastQC's installed renderer and combine its saved sample data."""
    if previous is not None:
        for index, old_section in enumerate(previous.sections):
            if not _is_sequence_content(old_section.content):
                continue
            section = next((s for s in module.sections if _is_sequence_content(s.content)), None)
            if section is None:
                module.sections.insert(min(index, len(module.sections)), old_section)
            else:
                section.content += "\n\n" + old_section.content

    # The JS keeps one payload per module, so all heatmap sections collapse into the first.
    sections = [s for s in module.sections if _is_sequence_content(s.content)]
    if not sections:
        return
    parser = _SequenceContentParser()
    for section in sections:
        parser.feed(section.content)
    parser.close()
    if not parser.payloads:
        return

    samples: dict[str, Any] = {}
    # The parquet loader places the newly loaded content before existing content.
    # Merge by sample name, giving that new report precedence for shared samples.
    for payload in reversed(parser.payloads):
        if (
            not isinstance(payload, list)
            or len(payload) != 2
            or payload[0] != module.anchor
            or not isinstance(payload[1], dict)
        ):
            raise ValueError(
                f"Invalid FastQC sequence content in section {sections[0].anchor!r} of module {module.anchor!r}"
            )
        samples.update(payload[1])

    if rename_sample is not None:
        samples = {rename_sample(sample): values for sample, values in samples.items()}

    plot_anchor = report.clean_htmlid(parser.plot_anchor or f"{module.anchor}_per_base_sequence_content_plot")
    sections[0].content = sequence_content_html(str(module.anchor), plot_anchor, dict(sorted(samples.items())))
    module.sections = [s for s in module.sections if not any(s is extra for extra in sections[1:])]
    module.css.update(CSS)
    module.js.update(JS)
