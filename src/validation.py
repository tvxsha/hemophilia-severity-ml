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