from pathlib import Path

import pytest

from hyraxdotplot.coverage import CoverageWindow
from hyraxdotplot.parsers.bed import parse_bed

FIXTURES = Path(__file__).parent / "fixtures"


def test_parse_query_coverage():
    windows = parse_bed(FIXTURES / "query_coverage.bed")

    assert len(windows) == 10


def test_parse_target_coverage():
    windows = parse_bed(FIXTURES / "target_coverage.bed")

    assert len(windows) == 9


def test_parse_returns_coverage_windows():
    windows = parse_bed(FIXTURES / "query_coverage.bed")

    assert all(isinstance(window, CoverageWindow) for window in windows)


def test_parse_first_record():
    windows = parse_bed(FIXTURES / "query_coverage.bed")

    assert windows[0] == CoverageWindow(
        contig="contig_1",
        start=0,
        end=200,
        depth=25.5,
    )


def test_parse_preserves_order():
    windows = parse_bed(FIXTURES / "query_coverage.bed")

    assert windows[0].contig == "contig_1"
    assert windows[-1].contig == "contig_3"


def test_parse_zero_coverage():
    windows = parse_bed(FIXTURES / "query_coverage.bed")

    assert windows[8].depth == 0


def test_parse_variable_window_sizes():
    windows = parse_bed(FIXTURES / "target_coverage.bed")

    assert windows[0].span == 300
    assert windows[-1].span == 100


def test_parse_empty_file(tmp_path):
    path = tmp_path / "empty.bed"
    path.write_text("")

    assert parse_bed(path) == []


def test_parse_blank_lines(tmp_path):
    path = tmp_path / "coverage.bed"
    path.write_text("\ncontig_1\t0\t100\t25\n\ncontig_1\t100\t200\t30\n\n")

    assert len(parse_bed(path)) == 2


def test_parse_comments(tmp_path):
    path = tmp_path / "coverage.bed"
    path.write_text("# Coverage data\ncontig_1\t0\t100\t25\n# Another comment\n")

    assert len(parse_bed(path)) == 1


def test_parse_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        parse_bed(tmp_path / "missing.bed")


@pytest.mark.parametrize(
    "record",
    [
        "contig_1\t0\t100",
        "contig_1\tabc\t100\t25",
        "contig_1\t0\tabc\t25",
        "contig_1\t0\t100\tabc",
        "contig_1\t-1\t100\t25",
        "contig_1\t100\t100\t25",
        "contig_1\t200\t100\t25",
        "contig_1\t0\t100\t-25",
        "contig_1\t0\t100\tnan",
        "contig_1\t0\t100\tinf",
        "\t0\t100\t25",
    ],
)
def test_parse_invalid_record(tmp_path, record):
    path = tmp_path / "invalid.bed"
    path.write_text(record + "\n")

    with pytest.raises(ValueError):
        parse_bed(path)


def test_parse_error_contains_line_number(tmp_path):
    path = tmp_path / "invalid.bed"
    path.write_text("contig_1\t0\t100\t25\ncontig_1\t100\t200\t30\ninvalid_record\n")

    with pytest.raises(ValueError, match="line 3"):
        parse_bed(path)


def test_parse_error_contains_filename(tmp_path):
    path = tmp_path / "invalid.bed"
    path.write_text("invalid_record\n")

    with pytest.raises(ValueError, match="invalid.bed"):
        parse_bed(path)


def test_parse_additional_columns(tmp_path):
    path = tmp_path / "coverage.bed"
    path.write_text("contig_1\t0\t100\t25\tpotato\n")
    windows = parse_bed(path)

    assert windows[0] == CoverageWindow(contig="contig_1", start=0, end=100, depth=25)
