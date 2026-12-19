"""
User-written input files saved with a UTF-8 byte order mark (BOM), as Excel and some
Windows editors do, must parse the same as files without one.
"""

from pathlib import Path

import multiqc
from multiqc import config
from multiqc.core.update_config import ClConfig

TABLE = "# id: bom_table\n# plot_type: table\nSample\tvalue\ns1\t5\n"


def _run(analysis_path: Path, tmp_path: Path, **kwargs) -> None:
    multiqc.run(
        str(analysis_path),
        cfg=ClConfig(output_dir=str(tmp_path / "report"), no_ai=True, strict=True, **kwargs),
    )


def test_custom_content_header_with_bom(tmp_path):
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "table_mqc.tsv").write_text(TABLE, encoding="utf-8-sig")
    _run(tmp_path / "data", tmp_path)
    assert multiqc.list_samples() == ["s1"]
    assert "bom_table" in multiqc.list_modules()


def test_replace_names_with_bom(tmp_path):
    replace = tmp_path / "replace.tsv"
    replace.write_text("s1\trenamed\n", encoding="utf-8-sig")
    config.load_replace_names(replace)
    assert config.sample_names_replace == {"s1": "renamed"}


def test_file_list_with_bom(tmp_path):
    table = tmp_path / "table_mqc.tsv"
    table.write_text(TABLE, encoding="utf-8")
    file_list = tmp_path / "files.txt"
    file_list.write_text(f"{table}\n", encoding="utf-8-sig")
    _run(file_list, tmp_path, file_list=True)
    assert multiqc.list_samples() == ["s1"]
