from pathlib import Path

from hyraxdotplot.coverage import CoverageWindow


def _parse_bed_line(line: str) -> CoverageWindow:
    """Parse a given line in a bed file and return a CoverageWindow object"""
    fields = line.rstrip("\r\n").split("\t")

    if len(fields) < 4:
        raise ValueError(
            "Bed file record must contain at least 4 columns, in a tab-separated fashion: contig\tstart\tend\tcoverage"
        )

    return CoverageWindow(
        contig=fields[0],
        start=int(fields[1]),
        end=int(fields[2]),
        depth=float(fields[3]),
    )


def parse_bed(path: str | Path) -> list[CoverageWindow]:
    windows: list[CoverageWindow] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                continue
            try:
                window = _parse_bed_line(line)
            except ValueError as exc:
                raise ValueError(f"{path}: line {line_number}: {exc}") from exc

            windows.append(window)
    return windows
