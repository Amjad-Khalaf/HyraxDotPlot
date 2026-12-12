from dataclasses import replace
from pathlib import Path

import pytest

from hyraxdotplot.assembly import Assembly
from hyraxdotplot.coverage import CoverageWindow
from hyraxdotplot.models import Alignment
from hyraxdotplot.parsers.nucmer import parse_nucmer
from hyraxdotplot.parsers.paf import parse_paf
from hyraxdotplot.validation import (
    validate_alignment,
    validate_alignments,
    validate_coverage_window,
    validate_coverage_windows,
)

FIXTURE_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def query_assembly():
    return Assembly.from_fai(FIXTURE_DIR / "example.fai")


@pytest.fixture
def target_assembly():
    return Assembly.from_fai(FIXTURE_DIR / "target.fai")


@pytest.fixture
def example_alignment():
    return Alignment(
        query="contig_1",
        target="contig_5",
        query_start=200,
        query_end=600,
        target_start=400,
        target_end=800,
        identity=99.0,
        strand="+",
    )


@pytest.fixture
def coverage_assembly():
    return Assembly.from_fai(Path(__file__).parent / "fixtures" / "example.fai")


def test_valid_alignment(example_alignment, query_assembly, target_assembly):
    assert (
        validate_alignment(example_alignment, query_assembly, target_assembly) is None
    )


def test_alignment_at_contig_boundary(
    example_alignment, query_assembly, target_assembly
):
    alignment = replace(
        example_alignment,
        query_start=0,
        query_end=1000,
        target_start=0,
        target_end=1500,
    )

    validate_alignment(alignment, query_assembly, target_assembly)


def test_valid_reverse_alignment(example_alignment, query_assembly, target_assembly):
    alignment = replace(example_alignment, strand="-")

    validate_alignment(alignment, query_assembly, target_assembly)


@pytest.mark.parametrize(
    "changes,error_message",
    [
        (
            {"query": "unknown_contig"},
            "Query contig",
        ),
        (
            {"target": "unknown_contig"},
            "Target contig",
        ),
        (
            {"query_end": 1001},
            "Query alignment end",
        ),
        (
            {"target_end": 1501},
            "Target alignment end",
        ),
    ],
)
def test_invalid_alignment(
    example_alignment, query_assembly, target_assembly, changes, error_message
):
    alignment = replace(example_alignment, **changes)

    with pytest.raises(ValueError, match=error_message):
        validate_alignment(
            alignment,
            query_assembly,
            target_assembly,
        )


def test_validate_multiple_alignments(
    example_alignment, query_assembly, target_assembly
):
    alignments = [example_alignment, replace(example_alignment, strand="-")]

    validate_alignments(alignments, query_assembly, target_assembly)


def test_validate_empty_alignments(query_assembly, target_assembly):
    validate_alignments([], query_assembly, target_assembly)


def test_validate_invalid_second_alignment(
    example_alignment, query_assembly, target_assembly
):
    alignments = [example_alignment, replace(example_alignment, query_end=1001)]

    with pytest.raises(ValueError, match="Alignment 2:"):
        validate_alignments(alignments, query_assembly, target_assembly)


def test_validate_paf_alignments(query_assembly, target_assembly):
    alignments = parse_paf(FIXTURE_DIR / "example.paf")

    validate_alignments(alignments, query_assembly, target_assembly)


def test_validate_nucmer_alignments(query_assembly, target_assembly):
    alignments = parse_nucmer(FIXTURE_DIR / "example.coords")

    validate_alignments(alignments, query_assembly, target_assembly)


def test_swapped_assemblies(query_assembly, target_assembly):
    alignments = parse_paf(FIXTURE_DIR / "example.paf")

    with pytest.raises(ValueError, match="Query contig"):
        validate_alignments(alignments, target_assembly, query_assembly)


def test_validate_valid_coverage_window(coverage_assembly):
    window = CoverageWindow("contig_1", 100, 200, 25.5)

    validate_coverage_window(window, coverage_assembly)


def test_validate_unknown_coverage_contig(coverage_assembly):
    window = CoverageWindow("unknown", 0, 100, 25)

    with pytest.raises(ValueError, match="Unknown coverage contig"):
        validate_coverage_window(window, coverage_assembly)


def test_validate_coverage_outside_contig(coverage_assembly):
    window = CoverageWindow("contig_1", 900, 1100, 25)

    with pytest.raises(
        ValueError, match="Coverage window end coordinate exceeds contigs length"
    ):
        validate_coverage_window(window, coverage_assembly)


def test_validate_coverage_at_contig_boundary(coverage_assembly):
    window = CoverageWindow("contig_1", 900, 1000, 25)

    validate_coverage_window(window, coverage_assembly)


def test_validate_full_contig_coverage(coverage_assembly):
    window = CoverageWindow("contig_1", 0, 1000, 25)

    validate_coverage_window(window, coverage_assembly)


def test_validate_multiple_coverage_windows(coverage_assembly):
    windows = [
        CoverageWindow("contig_1", 0, 100, 25),
        CoverageWindow("contig_2", 0, 100, 30),
    ]

    validate_coverage_windows(windows, coverage_assembly)


def test_validate_empty_coverage_windows(coverage_assembly):
    validate_coverage_windows([], coverage_assembly)


def test_validate_invalid_coverage_window_index(coverage_assembly):
    windows = [
        CoverageWindow("contig_1", 0, 100, 25),
        CoverageWindow("unknown", 0, 100, 30),
    ]

    with pytest.raises(ValueError, match="Coverage window 2"):
        validate_coverage_windows(windows, coverage_assembly)
