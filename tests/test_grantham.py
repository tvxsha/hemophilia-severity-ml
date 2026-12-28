"""Tests for the Grantham distance table (MA-4)."""
import math

import pytest

from src.grantham import DISTANCES, ORDER, grantham_distance


def test_matrix_is_complete():
    assert len(ORDER) == 20
    assert len(DISTANCES) == 400


def test_self_distance_is_zero():
    for aa in ORDER:
        assert grantham_distance(aa, aa) == 0


def test_symmetric():
    for a in ORDER:
        for b in ORDER:
            assert DISTANCES[(a, b)] == DISTANCES[(b, a)]


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        ("L", "I", 5),     # smallest in Table 2
        ("C", "W", 215),   # largest in Table 2
        ("S", "F", 155),
        ("S", "R", 110),
        ("R", "L", 102),
        ("D", "E", 45),
        ("G", "W", 184),
        ("M", "V", 21),
    ],
)
def test_published_values(ref, alt, expected):
    assert grantham_distance(ref, alt) == expected


def test_range_matches_published_table():
    off_diagonal = [v for (a, b), v in DISTANCES.items() if a != b]
    assert min(off_diagonal) == 5
    assert max(off_diagonal) == 215


@pytest.mark.parametrize("ref,alt", [("*", "L"), ("L", "*"), (None, "L"), ("L", None), ("X", "L")])
def test_non_standard_residues_give_nan(ref, alt):
    assert math.isnan(grantham_distance(ref, alt))