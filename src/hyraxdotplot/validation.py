from hyraxdotplot.assembly import Assembly
from hyraxdotplot.coverage import CoverageWindow
from hyraxdotplot.models import Alignment

"""Up to this point, all internal checks and unit tests confirm the integrity of the generated objects. The point of this part is to check whether the Alignment and Assembly objects are coherent"""


def validate_alignment(
    alignment: Alignment, query_assembly: Assembly, target_assembly: Assembly
) -> None:
    "Validate an alignment against its corresponding assemblies"

    if alignment.query not in query_assembly.contigs:
        raise ValueError(
            f"Query contig '{alignment.query}' not found in query assembly. Something has gone wrong..."
        )

    if alignment.target not in target_assembly.contigs:
        raise ValueError(
            f"Target contig '{alignment.target}' not found in target assembly. Something has gone wrong..."
        )

    query_contig = query_assembly.contigs[alignment.query]
    target_contig = target_assembly.contigs[alignment.target]

    if alignment.query_end > query_contig.length:
        raise ValueError(
            f"Query alignment end ({alignment.query_end}) exceeds contig '{alignment.query}' length ({query_contig.length}). Something has gone wrong..."
        )

    if alignment.target_end > target_contig.length:
        raise ValueError(
            f"Target alignment end ({alignment.target_end}) exceeds contig '{alignment.target}' length ({target_contig.length}). Something has gone wrong..."
        )


def validate_alignments(
    alignments: list[Alignment], query_assembly: Assembly, target_assembly: Assembly
) -> None:
    "Validate a collection of alignments against their two corresponding assemblies"

    for index, alignment in enumerate(alignments, start=1):
        try:
            validate_alignment(alignment, query_assembly, target_assembly)
        except ValueError as exc:
            raise ValueError(f"Alignment {index}: {exc}") from exc


def validate_coverage_window(window: CoverageWindow, assembly: Assembly) -> None:
    """Validate a coverage window against its corresponding assemblies"""

    if window.contig not in assembly.contigs:
        raise ValueError(f"Unknown coverage contig: {window.contig}")

    contig = assembly.contigs[window.contig]
    if window.end > contig.length:
        raise ValueError(
            f"Coverage window end coordinate exceeds contigs length... {window.contig}  ({window.end} > {contig.length})"
        )


def validate_coverage_windows(
    windows: list[CoverageWindow], assembly: Assembly
) -> None:
    """Validate a collection of coverage windowS against their corresponding assemblies"""

    for index, window in enumerate(windows, start=1):
        try:
            validate_coverage_window(window, assembly)
        except ValueError as exc:
            raise ValueError(f"Coverage window {index}: {exc}") from exc
