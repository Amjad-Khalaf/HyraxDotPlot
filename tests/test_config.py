import pytest

from hyraxdotplot.plotting.config import LayoutConfig


def test_layout_config_defaults():
    config = LayoutConfig()

    assert config.coverage_height == 150
    assert config.coverage_width == 180
    assert config.coverage_colour == "#56B4E9"


def test_layout_config_custom_values():
    config = LayoutConfig(
        coverage_height=200,
        coverage_width=250,
        coverage_colour="blue",
    )

    assert config.coverage_height == 200
    assert config.coverage_width == 250
    assert config.coverage_colour == "blue"


@pytest.mark.parametrize("height", [0, -100])
def test_invalid_coverage_height(height):
    with pytest.raises(ValueError, match="height"):
        LayoutConfig(coverage_height=height)


@pytest.mark.parametrize("width", [0, -100])
def test_invalid_coverage_width(width):
    with pytest.raises(ValueError, match="width"):
        LayoutConfig(coverage_width=width)
