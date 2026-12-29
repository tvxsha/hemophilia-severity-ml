"""Checks on the conservation table, if it has been built (MA-5)."""
import csv

import pytest

from src.config import DATA_REF, PROTEIN_LENGTH

CONSERVATION = DATA_REF / "conservation_f8_f9.csv"
pytestmark = pytest.mark.skipif(
    not CONSERVATION.exists(),
    reason="conservation_f8_f9.csv not built; run python -m src.build_conservation",
)


def _rows():
    with open(CONSERVATION, newline="") as f:
        return list(csv.DictReader(f))


def test_covers_every_residue_once():
    rows = _rows()
    for gene, length in PROTEIN_LENGTH.items():
        positions = [int(r["position"]) for r in rows if r["gene"] == gene]
        assert positions == list(range(1, length + 1)), f"{gene}: positions are not 1..{length}"


def test_scores_are_in_range():
    for r in _rows():
        if r["conservation"] == "":
            continue
        value = float(r["conservation"])
        assert 0.0 <= value <= 1.0, f"{r['gene']} {r['position']}: {value} out of range"


def test_most_positions_are_scored():
    rows = _rows()
    scored = sum(1 for r in rows if r["conservation"] != "")
    assert scored > 0.5 * len(rows), "fewer than half the positions have a score"