from pathlib import Path

import pytest
from bokeh.models import ColumnDataSource, Range1d
from bokeh.models.glyphs import HBar, VBar

from hyraxdotplot.assembly import Assembly
from hyraxdotplot.parsers.bed import parse_bed
from hyraxdotplot.plotting.tracks import create_coverage_source, create_coverage_track
from hyraxdotplot.projection import project_coverage_windows

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def query_coverage():
    assembly = Assembly.from_fai(FIXTURES / "example.fai")
    windows = parse_bed(FIXTURES / "query_coverage.bed")
    return project_coverage_windows(windows, assembly)


@pytest.fixture
def target_coverage():
    assembly = Assembly.from_fai(FIXTURES / "target.fai")
    windows = parse_bed(FIXTURES / "target_coverage.bed")
    return project_coverage_windows(windows, assembly)


def test_create_coverage_source(query_coverage):
    source = create_coverage_source(query_coverage)
    assert isinstance(source, ColumnDataSource)


def test_create_coverage_length(query_coverage):
    source = create_coverage_source(query_coverage)
    assert len(source.data["depth"]) == 10


def test_create_coverage_columns(query_coverage):
    source = create_coverage_source(query_coverage)
    assert set(source.data) == {
        "contig",
        "start",
        "end",
        "global_start",
        "global_end",
        "midpoint",
        "span",
        "depth",
    }


def test_coverage_source_coordinates(query_coverage):
    source = create_coverage_source(query_coverage)

    assert source.data["global_start"][0] == 0
    assert source.data["global_end"][-1] == 2000


def test_coverage_source_float_depth(query_coverage):
    source = create_coverage_source(query_coverage)

    assert source.data["depth"][0] == 25.5


def test_coverage_source_zero_depth(query_coverage):
    source = create_coverage_source(query_coverage)

    assert source.data["depth"][8] == 0


def test_coverage_source_variable_spans(target_coverage):
    source = create_coverage_source(target_coverage)

    assert source.data["span"][0] == 300
    assert source.data["span"][-1] == 100


def test_empty_coverage_source():
    source = create_coverage_source([])
    assert all(len(column) == 0 for column in source.data.values())


def test_horizontal_coverage_track(query_coverage):
    track = create_coverage_track(
        query_coverage, Range1d(0, 2000), orientation="horizontal"
    )
    renderer = track.select_one({"name": "coverage"})
    assert isinstance(renderer.glyph, VBar)


def test_vertical_coverage_track(target_coverage):
    track = create_coverage_track(
        target_coverage, Range1d(0, 2500), orientation="vertical", width=150, height=650
    )
    renderer = track.select_one({"name": "coverage"})
    assert isinstance(renderer.glyph, HBar)


def test_horizontal_track_shares_range(query_coverage):
    genomic_range = Range1d(0, 2000)
    track = create_coverage_track(
        query_coverage, genomic_range, orientation="horizontal"
    )
    assert track.x_range is genomic_range


def test_vertical_track_shares_range(target_coverage):
    genomic_range = Range1d(0, 2500)
    track = create_coverage_track(
        target_coverage, genomic_range, orientation="vertical"
    )
    assert track.y_range is genomic_range


def test_coverage_track_dimensions(query_coverage):
    track = create_coverage_track(
        query_coverage,
        Range1d(0, 2000),
        orientation="horizontal",
        width=800,
        height=200,
    )
    assert track.width == 800
    assert track.height == 200


def test_coverage_depth_range(query_coverage):
    track = create_coverage_track(
        query_coverage, Range1d(0, 2000), orientation="horizontal"
    )
    assert track.y_range.start == 0
    assert track.y_range.end == pytest.approx(60.5)


def test_empty_coverage_track():
    track = create_coverage_track([], Range1d(0, 2000), orientation="horizontal")
    assert track.y_range.start == 0
    assert track.y_range.end == 1


def test_zero_depth_coverage_track(query_coverage):
    windows = [item for item in query_coverage if item.window.depth == 0]
    assert len(windows) == 1

    track = create_coverage_track(windows, Range1d(0, 2000), orientation="horizontal")
    assert track.y_range.end == 1


def test_invalid_coverage_orientation(query_coverage):
    with pytest.raises(ValueError, match="orientation"):
        create_coverage_track(query_coverage, Range1d(0, 2000), orientation="potato")


@pytest.mark.parametrize(
    "width, height",
    [
        (0, 150),
        (-100, 150),
        (900, 0),
        (900, -100),
    ],
)
def test_invalid_coverage_dimensions(query_coverage, width, height):
    with pytest.raises(ValueError, match="dimension"):
        create_coverage_track(
            query_coverage,
            Range1d(0, 2000),
            orientation="horizontal",
            width=width,
            height=height,
        )
