from bokeh.layouts import gridplot
from bokeh.models import LayoutDOM

from hyraxdotplot.assembly import Assembly
from hyraxdotplot.plotting.config import DotPlotConfig, LayoutConfig
from hyraxdotplot.plotting.dotplot import create_dotplot
from hyraxdotplot.plotting.tracks import create_coverage_track
from hyraxdotplot.projection import ProjectedAlignment, ProjectedCoverageWindow


def create_plot_layout(
    alignments: list[ProjectedAlignment],
    query_assembly: Assembly,
    target_assembly: Assembly,
    query_coverage: list[ProjectedCoverageWindow] | None = None,
    target_coverage: list[ProjectedCoverageWindow] | None = None,
    dotplot_config: DotPlotConfig | None = None,
    layout_config: LayoutConfig | None = None,
) -> LayoutDOM:
    if dotplot_config is None:
        dotplot_config = DotPlotConfig()

    if layout_config is None:
        layout_config = LayoutConfig()

    dotplot = create_dotplot(
        alignments=alignments,
        query_assembly=query_assembly,
        target_assembly=target_assembly,
        config=dotplot_config,
    )

    dotplot.name = "dotplot"
    dotplot.sizing_mode = "stretch_both"

    query_track = None
    target_track = None

    if query_coverage is not None:
        query_track = create_coverage_track(
            windows=query_coverage,
            genomic_range=dotplot.x_range,
            orientation="horizontal",
            width=dotplot_config.width,
            height=layout_config.coverage_height,
            colour=layout_config.coverage_colour,
        )
        query_track.name = "query_coverage"
        query_track.sizing_mode = "stretch_width"

    if target_coverage is not None:
        target_track = create_coverage_track(
            windows=target_coverage,
            genomic_range=dotplot.y_range,
            orientation="vertical",
            width=layout_config.coverage_width,
            height=dotplot_config.height,
            colour=layout_config.coverage_colour,
        )
        target_track.name = "target_coverage"
        target_track.sizing_mode = "stretch_height"

    if query_track is None and target_track is None:
        return dotplot

    bottom_row = [dotplot]

    if target_track is not None:
        bottom_row.append(target_track)

    rows = []

    if query_track is not None:
        top_row = [query_track]

        if target_track is not None:
            top_row.append(None)

        rows.append(top_row)

    rows.append(bottom_row)

    layout = gridplot(
        rows,
        merge_tools=True,
        toolbar_location="above",
    )

    layout.sizing_mode = "stretch_both"

    layout.rows = (
        [f"{layout_config.coverage_height}px", "1fr"]
        if query_track is not None
        else ["1fr"]
    )

    layout.cols = (
        ["1fr", f"{layout_config.coverage_width}px"]
        if target_track is not None
        else ["1fr"]
    )

    return layout
