from pathlib import Path

from shiny import App

from hyraxdotplot.app.server import server
from hyraxdotplot.app.ui import app_ui

STATIC_DIR = Path(__file__).parent / "www"
app = App(app_ui, server, static_assets=STATIC_DIR)
