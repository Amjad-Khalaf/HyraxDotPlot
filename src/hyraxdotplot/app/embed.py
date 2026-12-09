from bokeh.embed import file_html
from bokeh.plotting import figure
from bokeh.resources import INLINE
from shiny import ui

def embed_bokeh_plot(plot: figure, height: int = 700):
    """Embed an interactive Bokeh figure in a shiny iframe"""

    if height <= 0:
        raise ValueError("iframe height must be a positive integer....")

    html = file_html(plot, INLINE, title = "HyraxDotPlot")

    return ui.tags.iframe(srcdoc = html, title = "Interactive genome alignment dot plot", sandbox = "allow-scripts allow-downloads", 
                          style = ("width: 100%; "
                                   f"height: {height}px; "
                                   "border: none;"))