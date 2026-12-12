from pathlib import Path

from shiny import run_app


def main() -> None:
    """Launch the app :)"""
    app_path = Path(__file__).parent / "app" / "app.py"
    run_app(str(app_path), launch_browser=True)
