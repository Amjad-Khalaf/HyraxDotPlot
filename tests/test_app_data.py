
from pathlib import Path

import pytest

from hyraxdotplot.app.data import LoadedData, load_data
from hyraxdotplot.assembly import Assembly
from hyraxdotplot.models import Alignment


FIXTURE_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def example_data():
    return load_data(
        query_path=FIXTURE_DIR / "example.fai",
        target_path=FIXTURE_DIR / "target.fai",
        alignment_path=FIXTURE_DIR / "example.paf",
        alignment_format="paf",
    )


def test_loaded_data_type(example_data):
    assert isinstance(example_data, LoadedData)


def test_loaded_assemblies(example_data):
    assert isinstance(
        example_data.query_assembly, Assembly
    )
    assert isinstance(
        example_data.target_assembly, Assembly
    )


def test_loaded_alignments(example_data):
    assert all(
        isinstance(alignment, Alignment)
        for alignment in example_data.alignments
    )


def test_alignment_count(example_data):
    assert example_data.alignment_count == 3


def test_assembly_lengths(example_data):
    assert example_data.query_assembly.total_length == 2000
    assert example_data.target_assembly.total_length == 2500


@pytest.mark.parametrize(
    "alignment_format,filename",
    [
        ("paf", "example.paf"),
        ("nucmer", "example.coords"),
    ],
)
def test_supported_formats(alignment_format, filename):
    data = load_data(
        query_path=FIXTURE_DIR / "example.fai",
        target_path=FIXTURE_DIR / "target.fai",
        alignment_path=FIXTURE_DIR / filename,
        alignment_format=alignment_format,
    )

    assert data.alignment_count == 3


def test_unsupported_format():
    with pytest.raises(
        ValueError,
        match="Unsupported alignment format",
    ):
        load_data(
            query_path=FIXTURE_DIR / "example.fai",
            target_path=FIXTURE_DIR / "target.fai",
            alignment_path=FIXTURE_DIR / "example.paf",
            alignment_format="unknown",
        )


def test_incompatible_assemblies():
    with pytest.raises(ValueError, match="Query contig"):
        load_data(
            query_path=FIXTURE_DIR / "target.fai",
            target_path=FIXTURE_DIR / "example.fai",
            alignment_path=FIXTURE_DIR / "example.paf",
            alignment_format="paf",
        )


def test_empty_alignment_file(tmp_path):
    path = tmp_path / "empty.paf"
    path.write_text("", encoding="utf-8")

    data = load_data(
        query_path=FIXTURE_DIR / "example.fai",
        target_path=FIXTURE_DIR / "target.fai",
        alignment_path=path,
        alignment_format="paf",
    )

    assert data.alignment_count == 0
    assert data.alignments == []