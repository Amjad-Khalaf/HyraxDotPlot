from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class CoverageWindow:
    """
    Represents sequencing read depth across a given genomic interval.
    Coordinates are zero-based (i.e. first position is 0), and half-open (excluding the "top" value)
    """

    contig: str
    start: int
    end: int
    depth: float

    def __post_init__(self) -> None:
        if not self.contig.strip():
            raise ValueError("Contig name cannot be empty")
        if not 0 <= self.start < self.end:
            raise ValueError(
                "Something is wrong with the coordinates you supplied. Start should be greater than or equal to 0, and end needs to be larger than start."
            )
        if not isfinite(self.depth) or self.depth < 0:
            raise ValueError("Sequencing depth must be finite and non-negative!")

    @property
    def span(self) -> int:
        return self.end - self.start

    @property
    def midpoint(self) -> float:
        return (self.end + self.start) / 2
