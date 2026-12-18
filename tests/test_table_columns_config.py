"""
Tests for the table_columns_placement config option.
"""

import logging
from pathlib import Path

from multiqc import config
from multiqc.utils.config_schema import MultiQCConfig

PLACEMENT = {"reads_mapped": 900, "Samtools": {"properly_paired": 1010}}


def test_flat_table_columns_placement_validates(tmp_path: Path, caplog) -> None:
    """A column ID may map straight to a weight, as it already can in table_columns_visible."""
    config_file = tmp_path / "config.yaml"
    config_file.write_text("table_columns_placement:\n  reads_mapped: 900\n  Samtools:\n    properly_paired: 1010\n")

    with caplog.at_level(logging.WARNING):
        config.load_config_file(config_file)

    assert "Config validation warning" not in caplog.text
    assert config.table_columns_placement["reads_mapped"] == 900
    assert config.table_columns_placement["Samtools"] == {"properly_paired": 1010}


def test_flat_table_columns_placement_in_config_model() -> None:
    """The config model, used when writing the data directory, accepts both forms."""
    model = MultiQCConfig(table_columns_placement=PLACEMENT)
    assert model.table_columns_placement == PLACEMENT
