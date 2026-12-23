"""Every severity value that actually appears in CHAMP and CHBMP.

The values and their row counts come from reading both CDC Excel files on
2026-12-23. A variant reported at more than one severity is dropped rather
than resolved to one class -- see docs/decisions.md (TV-12).

    pytest tests/test_severity_cases.py -v
"""
import pandas as pd
import pytest

from src.utils import normalise_severity

# (reported value, expected label or None to mean "dropped", rows in the CDC files)
SEVERITY_CASES = [
    # --- single severities ---------------------------------------------------
    ("Severe", "severe", "CHAMP 2353, CHBMP 721"),
    ("Mild", "mild", "CHAMP 772, CHBMP 185"),
    ("Moderate", "moderate", "CHAMP 521, CHBMP 247"),
    ("severe", "severe", "CHAMP 6, CHBMP 3 - both files mix capitalisation"),
    ("  Severe  ", "severe", "stray whitespace"),

    # --- reported at more than one severity: dropped (TV-12) -----------------
    # The order the curator wrote them in carries no meaning, so resolving to
    # the first word would give these two rows opposite labels.
    ("Severe/Moderate", None, "CHBMP 18"),
    ("Moderate/Severe", None, "CHAMP 64, CHBMP 3"),
    ("Mild/Moderate", None, "CHAMP 53"),
    ("Moderate/Mild", None, "CHBMP 7"),
    ("Mild/Severe", None, "CHAMP 6"),
    ("Mild/Moderate/Severe", None, "CHAMP 2"),
    ("Severe/Moderate/Mild", None, "CHBMP 1"),
    ("Mild/moderate", None, "CHAMP 1"),
    ("Variable", None, "CHBMP 10"),

    # --- no severity reported ------------------------------------------------
    ("Not reported", None, "CHAMP 248"),
    ("Not Reported", None, "CHAMP 6, CHBMP 204"),
    ("not reported", None, "CHAMP 2"),
    (None, None, "blank cell"),
    ("", None, "empty string"),

    # --- names a group, not one severity -------------------------------------
    ("non-severe", None, "common in papers; means mild or moderate"),
    ("not severe", None, "same"),
]


@pytest.mark.parametrize("value,expected,source", SEVERITY_CASES)
def test_normalise_severity(value, expected, source):
    got = normalise_severity(value)
    if expected is None:
        assert pd.isna(got), f"{value!r} ({source}) should be dropped, got {got!r}"
    else:
        assert got == expected, f"{value!r} ({source}) gave {got!r}, wanted {expected!r}"


def test_discordant_pairs_are_treated_the_same():
    """The bug this replaced: word order decided the label.

    CHBMP holds both spellings of the same situation, 18 rows of one and 3 of
    the other. Before TV-12 the first became "severe" and the second
    "moderate", so the same finding was labelled two different ways in one
    file. Now both are dropped.
    """
    assert pd.isna(normalise_severity("Severe/Moderate"))
    assert pd.isna(normalise_severity("Moderate/Severe"))