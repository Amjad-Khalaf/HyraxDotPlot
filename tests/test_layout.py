from pathlib import Path

import pytest
from bokeh.models import GridPlot, LayoutDOM
from bokeh.plotting import figure

from hyraxdotplot.assembly import Assembly
from hyraxdotplot.parsers.bed import parse_bed
from hyraxdotplot.parsers.paf import parse_paf
from hyraxdotplot.plotting.config import (
    DotPlotConfig,
    LayoutConfig,
)
from hyraxdotplot.plotting.layout import create_plot_layout
from hyraxdotplot.projection import (
    project_alignments,
    project_coverage_windows,
)

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def query_assembly():
    return Assembly.from_fai(FIXTURES / "example.fai")


@pytest.fixture
def target_assembly():
    return Assembly.from_fai(FIXTURES / "target.fai")


@pytest.fixture
def alignments(query_assembly, target_assembly):
    return project_alignments(
        parse_paf(FIXTURES / "example.paf"),
        query_assembly,
        target_assembly,
    )


@pytest.fixture
def query_coverage(query_assembly):
    return project_coverage_windows(
        parse_bed(FIXTURES / "query_coverage.bed"),
        query_assembly,
    )


@pytest.fixture
def target_coverage(target_assembly):
    return project_coverage_windows(
        parse_bed(FIXTURES / "target_coverage.bed"),
        target_assembly,
    )


@pytest.mark.parametrize(
    "include_query,include_target,expected_names",
    [
        (False, False, {"dotplot"}),
        (True, False, {"dotplot", "query_coverage"}),
        (False, True, {"dotplot", "target_coverage"}),
        (
            True,
            True,
            {"dotplot", "query_coverage", "target_coverage"},
        ),
    ],
)
def test_layout_combinations(
    alignments,
    query_assembly,
    target_assembly,
    query_coverage,
    target_coverage,
    include_query,
    include_target,
    expected_names,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=query_coverage if include_query else None,
        target_coverage=target_coverage if include_target else None,
    )

    plots = layout.select({"type": figure})

    names = {plot.name for plot in plots}

    assert names == expected_names


def test_layout_returns_layoutdom(
    alignments,
    query_assembly,
    target_assembly,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
    )

    assert isinstance(layout, LayoutDOM)


def test_layout_without_coverage_returns_figure(
    alignments,
    query_assembly,
    target_assembly,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
    )

    assert isinstance(layout, figure)


def test_layout_with_coverage_returns_gridplot(
    alignments,
    query_assembly,
    target_assembly,
    query_coverage,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=query_coverage,
    )

    assert isinstance(layout, GridPlot)


def test_query_coverage_shares_dotplot_range(
    alignments,
    query_assembly,
    target_assembly,
    query_coverage,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=query_coverage,
    )

    dotplot = layout.select_one({"name": "dotplot"})
    track = layout.select_one({"name": "query_coverage"})

    assert track.x_range is dotplot.x_range


def test_target_coverage_shares_dotplot_range(
    alignments,
    query_assembly,
    target_assembly,
    target_coverage,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        target_coverage=target_coverage,
    )

    dotplot = layout.select_one({"name": "dotplot"})
    track = layout.select_one({"name": "target_coverage"})

    assert track.y_range is dotplot.y_range


def test_combined_layout_positions(
    alignments,
    query_assembly,
    target_assembly,
    query_coverage,
    target_coverage,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=query_coverage,
        target_coverage=target_coverage,
    )

    positions = {
        child.name: (row, column) for child, row, column, *_ in layout.children
    }

    assert positions == {
        "query_coverage": (0, 0),
        "dotplot": (1, 0),
        "target_coverage": (1, 1),
    }


def test_layout_custom_dimensions(
    alignments,
    query_assembly,
    target_assembly,
    query_coverage,
    target_coverage,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=query_coverage,
        target_coverage=target_coverage,
        dotplot_config=DotPlotConfig(
            width=1000,
            height=800,
        ),
        layout_config=LayoutConfig(
            coverage_height=200,
            coverage_width=250,
        ),
    )

    dotplot = layout.select_one({"name": "dotplot"})
    query_track = layout.select_one({"name": "query_coverage"})
    target_track = layout.select_one({"name": "target_coverage"})

    assert dotplot.width == 1000
    assert dotplot.height == 800

    assert query_track.width == 1000
    assert query_track.height == 200

    assert target_track.width == 250
    assert target_track.height == 800


def test_layout_with_empty_coverage(
    alignments,
    query_assembly,
    target_assembly,
):
    layout = create_plot_layout(
        alignments,
        query_assembly,
        target_assembly,
        query_coverage=[],
    )

    track = layout.select_one({"name": "query_coverage"})

    assert track is not None

    renderer = track.select_one({"name": "coverage"})

    assert renderer.data_source.data["depth"] == []
