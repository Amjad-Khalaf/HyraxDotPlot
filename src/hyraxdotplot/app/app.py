from shiny import App
from hyraxdotplot.app.server import server
from hyraxdotplot.app.ui import app_ui

app = App(app_ui, server)