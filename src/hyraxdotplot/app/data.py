from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from hyraxdotplot.assembly import Assembly
from hyraxdotplot.coverage import CoverageWindow
from hyraxdotplot.models import Alignment
from hyraxdotplot.parsers.bed import parse_bed
from hyraxdotplot.parsers.nucmer import parse_nucmer
from hyraxdotplot.parsers.paf import parse_paf
from hyraxdotplot.validation import validate_alignments, validate_coverage_windows


@dataclass
class LoadedData:
    """Container for validated genome alignment data."""

    query_assembly: Assembly
    target_assembly: Assembly
    alignments: list[Alignment]

    @property
    def alignment_count(self) -> int:
        """Return the number of loaded alignments"""
        return len(self.alignments)


def load_data(
    query_path: str | Path,
    target_path: str | Path,
    alignment_path: str | Path,
    alignment_format: Literal["paf", "nucmer"],
) -> LoadedData:
    """Load and validate all required input files"""

    query = Assembly.from_fai(query_path)
    target = Assembly.from_fai(target_path)

    if alignment_format == "paf":
        alignments = parse_paf(alignment_path)
    elif alignment_format == "nucmer":
        alignments = parse_nucmer(alignment_path)
    else:
        raise ValueError(f"Unsupported alignment format: {alignment_format}")

    validate_alignments(alignments, query, target)

    return LoadedData(
        query_assembly=query, target_assembly=target, alignments=alignments
    )


def load_coverage(path: str | Path, assembly: Assembly) -> list[CoverageWindow]:
    windows = parse_bed(path)
    validate_coverage_windows(windows, assembly)
    return windows
