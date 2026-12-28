"""Sanity checks on the DOMAINS table (MA-3)."""
from src.config import PROTEIN_LENGTH
from src.features import DOMAINS


def test_no_overlapping_domains():
    for gene, doms in DOMAINS.items():
        ordered = sorted(doms, key=lambda d: d[1])
        for (n1, _, end1), (n2, start2, _) in zip(ordered, ordered[1:]):
            assert end1 < start2, f"{gene}: {n1} overlaps {n2}"


def test_boundaries_within_protein():
    for gene, doms in DOMAINS.items():
        length = PROTEIN_LENGTH[gene]
        for name, start, end in doms:
            assert 1 <= start <= end <= length, f"{gene}: {name} out of range"