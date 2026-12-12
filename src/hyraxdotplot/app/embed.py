from bokeh.embed import file_html
from bokeh.models import LayoutDOM
from bokeh.resources import INLINE
from shiny import ui


def embed_bokeh_plot(plot: LayoutDOM, height: int = 550):
    """Embed an interactive, resizable Bokeh figure in Shiny."""

    html = file_html(plot, INLINE, title="HyraxDotPlot")

    html = html.replace(
        "</head>",
        """
        <style>
            html, body {
                width: 100%;
                height: 100%;
                margin: 0;
                padding: 0;
                overflow: hidden;
            }
        </style>
        </head>
        """,
        1,
    )

    return ui.tags.iframe(
        srcdoc=html,
        title="Interactive genome alignment dotplot",
        sandbox="allow-scripts allow-downloads",
        class_="dotplot-iframe",
    )
