"""Small helpers shared by the cleaning and feature scripts."""
import re

import numpy as np
import pandas as pd

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}

# Papers spell a stop codon in several ways.
_STOP_CODES = {"*", "X", "Ter", "ter", "TER", "stop", "Stop", "STOP"}
_ONE_LETTER = set(THREE_TO_ONE.values()) - {"*"}

# Accepts every notation the screened papers use:
#   p.Arg2016Trp   p.(Arg2016Trp)   p.R2016W    (three-letter, bracketed, one-letter)
#   p.Arg2116*     p.Arg2116Ter     p.R75*      (stop as * or Ter)
#   p.Arg75stop    p.(Arg1985P)                 (word "stop", mixed codes)
_P_SUB = re.compile(
    r"p\.\(?"
    r"([A-Z][a-z]{2}|[A-Z])"                                   # reference residue
    r"(\d+)"                                                   # position
    r"(\*|Ter|ter|TER|stop|Stop|STOP|X|[A-Z][a-z]{2}|[A-Z])"   # new residue
    r"\)?$"
)


def _residue_to_one_letter(code, allow_stop):
    """'Arg' and 'R' both give 'R'; stop spellings give '*' where allowed."""
    if allow_stop and code in _STOP_CODES:
        return "*"
    if len(code) == 3:
        aa = THREE_TO_ONE.get(code)
        return None if aa == "*" and not allow_stop else aa
    return code if code in _ONE_LETTER else None


def parse_factor_level(value):
    """Turn a reported factor level into a number (% of normal).

    '<1' becomes 0.5, '2-3' becomes 2.5, blanks become NaN.
    """
    if pd.isna(value):
        return np.nan
    text = str(value).strip().replace("%", "").replace(",", ".")
    if text == "":
        return np.nan
    if text.startswith("<"):
        try:
            return float(text[1:]) / 2
        except ValueError:
            return np.nan
    if "-" in text[1:]:
        lo, hi = text.split("-", 1)
        try:
            return (float(lo) + float(hi)) / 2
        except ValueError:
            return np.nan
    try:
        return float(text)
    except ValueError:
        return np.nan


def severity_from_level(pct):
    """ISTH: severe <1%, moderate 1-5%, mild >5 to <40%. Otherwise NaN."""
    if pd.isna(pct):
        return np.nan
    if pct < 1:
        return "severe"
    if pct <= 5:
        return "moderate"
    if pct < 40:
        return "mild"
    return np.nan


_SEVERITY_STEMS = (("severe", "sev"), ("moderate", "mod"), ("mild", "mil"))


def normalise_severity(value):
    """Map a reported severity to mild/moderate/severe, or NaN if there isn't one.

    A value that names more than one severity is dropped rather than resolved.
    CHAMP and CHBMP record variants reported at different severities in
    different patients ("Moderate/Severe", "Severe/Moderate/Mild", "Variable"),
    and the order the curator happened to write them in carries no meaning --
    CHBMP holds both "Severe/Moderate" and "Moderate/Severe". Such a variant
    has no single true label, so training on one would teach the model
    something false. See docs/decisions.md (TV-12, 2026-12-23).
    """
    if pd.isna(value):
        return np.nan
    text = str(value).strip().lower()
    # "non-severe" names a group (mild or moderate), not one severity.
    if re.search(r"\b(non|not)[\s-]?sev", text):
        return np.nan
    found = {level for level, stem in _SEVERITY_STEMS if re.search(rf"\b{stem}", text)}
    return found.pop() if len(found) == 1 else np.nan

def parse_protein_change(hgvs_p):
    """Return (ref_aa, position, alt_aa) in one-letter code, or (None, None, None).

    Only single-residue substitutions are parsed. Frameshifts, in-frame
    deletions and p.(?) correctly give (None, None, None) -- they are not
    substitutions, so there is no single residue to report.
    """
    if pd.isna(hgvs_p):
        return None, None, None
    m = _P_SUB.search(str(hgvs_p).strip().replace(" ", ""))
    if not m:
        return None, None, None
    ref, pos, alt = m.groups()
    ref = _residue_to_one_letter(ref, allow_stop=False)
    alt = _residue_to_one_letter(alt, allow_stop=True)
    if ref is None or alt is None:
        return None, None, None
    return ref, int(pos), alt

def infer_variant_type(hgvs_c, hgvs_p):
    """Best-effort variant type from HGVS strings. Check odd cases by hand."""
    c = "" if pd.isna(hgvs_c) else str(hgvs_c).lower()
    p = "" if pd.isna(hgvs_p) else str(hgvs_p)

    if "inv" in c:
        return "inversion"
    # Whole-exon and whole-gene deletions are written with unknown breakpoints,
    # e.g. c.418-?_864+?del (Bach 2025). Without this they look like small indels.
    if "?" in c and "del" in c:
        return "large_deletion"
    if "fs" in p:
        return "frameshift"
    ref, pos, alt = parse_protein_change(p)
    if alt == "*" or p.endswith("*") or p.endswith("Ter"):
        return "nonsense"
    if ref and alt and ref == alt:
        return "synonymous"
    if ref and alt:
        return "missense"
    # intronic positions such as c.1271+1G>A or c.602-2A>G
    if re.search(r"c\.-?\d+[+-]\d+", c):
        return "splice"
    if any(k in c for k in ("del", "dup", "ins")):
        return "inframe_indel"
    if p.endswith("=") or p.endswith("=)"):
        return "synonymous"
    return "other"