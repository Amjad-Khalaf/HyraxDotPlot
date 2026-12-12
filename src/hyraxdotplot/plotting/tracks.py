from typing import Literal

from bokeh.models import ColumnDataSource, HoverTool, NoOverlap, Range1d
from bokeh.plotting import figure

from hyraxdotplot.projection import ProjectedCoverageWindow


def create_coverage_source(windows: list[ProjectedCoverageWindow]) -> ColumnDataSource:
    """Convert the list of projected coverage windows to a the bokeh data source"""

    return ColumnDataSource(
        data={
            "contig": [item.window.contig for item in windows],
            "start": [item.window.start for item in windows],
            "end": [item.window.end for item in windows],
            "global_start": [item.global_start for item in windows],
            "global_end": [item.global_end for item in windows],
            "midpoint": [item.midpoint for item in windows],
            "span": [item.span for item in windows],
            "depth": [item.window.depth for item in windows],
        }
    )


def create_coverage_track(
    windows: list[ProjectedCoverageWindow],
    genomic_range: Range1d,
    orientation: Literal["horizontal", "vertical"],
    width: int = 90,
    height: int = 150,
    colour: str = "#56B4E9",
) -> figure:
    """
    Creates the actual coverage tracks with a shared axis.
    Horizontal track -> x-axis genome
    Vertical track -> y-axis genome
    """

    if orientation not in ("horizontal", "vertical"):
        raise ValueError("Invalid coverage track orientation")

    if width <= 0 or height <= 0:
        raise ValueError("Track dimensions must be positive")

    source = create_coverage_source(windows)

    max_depth = max((item.window.depth for item in windows), default=0)
    depth_range = Range1d(start=0, end=max(1.0, max_depth * 1.1))

    if orientation == "horizontal":
        plot = figure(
            width=width,
            height=height,
            x_range=genomic_range,
            y_range=depth_range,
            y_axis_label="Coverage",
            tools="pan,wheel_zoom,reset",
            active_scroll="wheel_zoom",
            toolbar_location=None,
        )
        renderer = plot.vbar(
            x="midpoint",
            width="span",
            bottom=0,
            top="depth",
            source=source,
            fill_color=colour,
            line_color=None,
            name="coverage",
        )
        plot.xaxis.visible = False
    else:
        plot = figure(
            width=width,
            height=height,
            y_range=genomic_range,
            x_range=depth_range,
            x_axis_label="Coverage",
            tools="pan,wheel_zoom,reset",
            active_scroll="wheel_zoom",
            toolbar_location=None,
        )
        renderer = plot.hbar(
            y="midpoint",
            height="span",
            left=0,
            right="depth",
            source=source,
            fill_color=colour,
            line_color=None,
            name="coverage",
        )
        plot.yaxis.visible = False

    plot.grid.visible = False
    plot.add_tools(
        HoverTool(
            renderers=[renderer],
            tooltips=[
                ("Contig", "@contig"),
                ("Start", "@start{0,0}"),
                ("End", "@end{0,0}"),
                ("Window size", "@span{0,0} bp"),
                ("Coverage", "@depth{0.00}"),
            ],
        )
    )
    if orientation == "horizontal":
        plot.yaxis.major_label_policy = NoOverlap(min_distance=15)
    else:
        plot.xaxis.major_label_policy = NoOverlap(min_distance=15)
    return plot
