import pytest

from multiqc.plots.table_object import SECTION_COLORS
from multiqc.utils.mqc_colour import color_to_rgb_string, contrasting_text_colour


@pytest.mark.parametrize(
    "color, expected",
    [
        (None, "rgb(0,0,0)"),
        ("rgb(255,0,0)", "rgb(255,0,0)"),
        ("rgba(255,0,0,0.5)", "rgba(255,0,0,0.5)"),
        ("77,175,74", "rgb(77,175,74)"),
        (" 77, 175 ,74 ", "rgb(77,175,74)"),
        ("#4daf4a", "rgb(77,175,74)"),
        ("#ffffff", "rgb(255,255,255)"),
        ("#000000", "rgb(0,0,0)"),
        ("red", "rgb(255,0,0)"),
    ],
)
def test_color_to_rgb_string(color, expected):
    assert color_to_rgb_string(color) == expected


@pytest.mark.parametrize("color", SECTION_COLORS)
def test_table_section_colors_convert_without_warning(color, caplog):
    """Table columns store their color as a bare "r,g,b" triplet, and violin
    plots pass it straight to color_to_rgb_string. Those used to fall back to
    black with an "Error converting color" warning."""
    assert color_to_rgb_string(color) == f"rgb({color})"
    assert "Error converting color" not in caplog.text


@pytest.mark.parametrize(
    "background, expected",
    [
        ("#337ab7", "#fff"),
        ("#5cb85c", "#000"),
        ("#f0ad4e", "#000"),
        ("navy", "#fff"),
        ("rgb(255,255,0)", "#000"),
        ("rgba(27,158,119,0.5)", "inherit"),
    ],
)
def test_contrasting_text_colour(background, expected):
    assert contrasting_text_colour(background) == expected
