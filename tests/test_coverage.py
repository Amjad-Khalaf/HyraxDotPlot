import pytest
from hyraxdotplot.coverage import CoverageWindow
from dataclasses import FrozenInstanceError


def test_create_coverage_window():
    window = CoverageWindow(contig = "contig_1", start=100, end = 200, depth = 25.5)
    assert window.contig == "contig_1"
    assert window.start == 100
    assert window.end == 200
    assert window.depth == 25.5


def test_coverage_span():
    window = CoverageWindow(contig = "contig_1", start=100, end = 200, depth = 25.5)
    assert window.span == 100


def test_coverage_midpoint():
    window = CoverageWindow(contig = "contig_1", start=100, end = 200, depth = 25.5)
    assert window.midpoint == 150.0


def test_midpoint_float():
    window = CoverageWindow(contig = "contig_1", start=100, end = 201, depth = 25.5)
    assert window.midpoint == 150.5


def test_zero_coverage():
    window = CoverageWindow(contig = "contig_1", start=100, end = 201, depth = 0)
    assert window.depth == 0


@pytest.mark.parametrize(
    "start,end",
    [
    (-1,100),
    (100,100),
    (200,100),
    ]
)
def test_invalid_coordinates(start, end):
    with pytest.raises(ValueError, match="Something is wrong with the coordinates you supplied"):
        CoverageWindow("contig_1", start, end, 25.0)


@pytest.mark.parametrize(
    "depth",
    [
    -1,
    float("nan"),
    float("inf"),
    float("-inf")
    ]
)
def test_invalid_depth(depth):
    with pytest.raises(ValueError, match="Sequencing depth must be finite and non-negative!"):
        CoverageWindow("contig_1", 100, 300, depth)


def test_coverage_window_is_immutable():
    window = CoverageWindow("contig_1", 0, 100, 25)
    with pytest.raises(FrozenInstanceError):
        window.depth = 50