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

# p.Arg2016Trp, p.(Arg2016Trp), p.Arg2116*, p.Arg2116Ter
_P_SUB = re.compile(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)\)?$")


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


def normalise_severity(value):
    """Map free-text severity ('Severe', 'mod', 'Mild ') to mild/moderate/severe."""
    if pd.isna(value):
        return np.nan
    text = str(value).strip().lower()
    if text.startswith("sev"):
        return "severe"
    if text.startswith("mod"):
        return "moderate"
    if text.startswith("mil"):
        return "mild"
    return np.nan


def parse_protein_change(hgvs_p):
    """Return (ref_aa, position, alt_aa) in one-letter code, or (None, None, None)."""
    if pd.isna(hgvs_p):
        return None, None, None
    m = _P_SUB.search(str(hgvs_p).strip())
    if not m:
        return None, None, None
    ref, pos, alt = m.groups()
    alt = "*" if alt in ("*", "Ter") else THREE_TO_ONE.get(alt)
    return THREE_TO_ONE.get(ref), int(pos), alt


def infer_variant_type(hgvs_c, hgvs_p):
    """Best-effort variant type from HGVS strings. Check odd cases by hand."""
    c = "" if pd.isna(hgvs_c) else str(hgvs_c).lower()
    p = "" if pd.isna(hgvs_p) else str(hgvs_p)

    if "inv" in c:
        return "inversion"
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