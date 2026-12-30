"""Catch wrong variant notation before it reaches Dataset B.

The guide tells extractors what HGVS looks like, but a guide only helps people
who read it. These checks are the backstop: a paper CSV written in legacy
genomic numbering parses cleanly, reports no problems, and silently loses every
feature that depends on the variant -- which is far worse than failing loudly.

Each function returns a boolean Series, True where the row is wrong, so they
drop straight into the `checks` dict in clean_papers.py.
"""
import re

import pandas as pd

NON_ASCII = re.compile(r"[^\x00-\x7F]")

# Inversions carry "inv22"/"inv1" in hgvs_c, and large deletions may carry
# nothing at all. Neither has an HGVS cDNA name, so neither is checked.
STRUCTURAL = ("inversion", "large_deletion")


def _text(series):
    return series.fillna("").astype(str).str.strip()


def bad_hgvs_c(hgvs_c, variant_type):
    """True where a cDNA change is present but is not HGVS.

    Catches legacy genomic numbering (30105A>C), bare cDNA positions without
    the prefix (653A>C) and genomic notation (g.30105A>C). An empty value is
    left to the existing "no variant" check.
    """
    text = _text(hgvs_c)
    structural = _text(variant_type).str.lower().isin(STRUCTURAL)
    return (text != "") & ~structural & ~text.str.startswith("c.")


def bad_hgvs_p(hgvs_p):
    """True where a protein change is present but lacks the p. prefix.

    Without it parse_protein_change() returns (None, None, None), so the row
    gets no reference or alternate residue, no AlphaMissense score and no
    delta_* features -- and nothing anywhere says so.
    """
    text = _text(hgvs_p)
    return (text != "") & ~text.str.startswith("p.")


def has_non_ascii(*columns):
    """True where any given column holds a non-ASCII character.

    Copying a variant out of a PDF usually brings the arrow (U+2192) across
    instead of '>', and sometimes a non-breaking space or an en dash.
    """
    flagged = None
    for column in columns:
        hit = _text(column).str.contains(NON_ASCII, regex=True)
        flagged = hit if flagged is None else (flagged | hit)
    return flagged if flagged is not None else pd.Series(dtype=bool)
# RA-9: genetic code for the standard nuclear genetic code.
_CODON_ORDER = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
_AA_ORDER = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)
_CODON_TABLE = dict(zip(_CODON_ORDER, _AA_ORDER))
_SIMPLE_C_SUB = re.compile(r"^c\.([1-9]\d*)([ACGT])>([ACGT])$")


def bad_hgvs_c_p_mismatch(hgvs_c, hgvs_p):
    """Flag simple coding SNVs incompatible with a parsed protein substitution.

    This checks whether at least one possible codon, given the reported
    changed base, can produce the stated amino-acid substitution. It does
    not replace transcript-specific reference-sequence validation.

    Complex HGVS expressions and unparseable protein changes are not tested.
    """
    from itertools import product
    from src.utils import parse_protein_change

    c_text = _text(hgvs_c)
    p_text = _text(hgvs_p)
    results = []

    for c_value, p_value in zip(c_text, p_text):
        match = _SIMPLE_C_SUB.fullmatch(c_value)
        protein = parse_protein_change(p_value)

        if not match or protein == (None, None, None):
            results.append(False)
            continue

        c_pos, ref_base, alt_base = match.groups()
        c_pos = int(c_pos)
        ref_aa, p_pos, alt_aa = protein

        expected_p_pos = (c_pos + 2) // 3
        if p_pos != expected_p_pos:
            results.append(True)
            continue

        base_index = (c_pos - 1) % 3
        possible = False

        other_positions = [i for i in range(3) if i != base_index]
        for other_bases in product("ACGT", repeat=2):
            bases = [""] * 3
            bases[base_index] = ref_base
            for index, base in zip(other_positions, other_bases):
                bases[index] = base

            ref_codon = "".join(bases)
            changed = bases.copy()
            changed[base_index] = alt_base
            alt_codon = "".join(changed)

            if (
                _CODON_TABLE[ref_codon] == ref_aa
                and _CODON_TABLE[alt_codon] == alt_aa
            ):
                possible = True
                break

        results.append(not possible)

    return pd.Series(results, index=hgvs_c.index, dtype=bool)


def bad_variant_type(variant_type, allowed_types):
    """Flag missing or unrecognised variant types without inferring replacements."""
    values = _text(variant_type).str.lower()
    allowed = {str(value).strip().lower() for value in allowed_types}
    return ~values.isin(allowed)
