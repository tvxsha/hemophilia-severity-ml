"""RA-9/TV-13: the notation checks that stop bad extractions reaching Dataset B.

The wrong examples are real: they come from the first version of
data/raw/papers/NorthIndiaHB.csv, which passed every other check with zero
problems while carrying legacy genomic numbering throughout.

    pytest tests/test_validation.py -v
"""
import pandas as pd
import pytest

from src.validation import bad_hgvs_c, bad_hgvs_p, has_non_ascii


def series(*values):
    return pd.Series(list(values), dtype=object)


# (hgvs_c, variant_type, should be flagged, why)
HGVS_C_CASES = [
    ("c.223C>T", "nonsense", False, "ordinary HGVS"),
    ("c.-35G>A", "other", False, "promoter variants are still HGVS"),
    ("c.418-?_864+?del", "large_deletion", False, "unknown breakpoints"),
    ("c.6871-6874delinsCA", "frameshift", False, "delins"),
    ("inv22", "inversion", False, "inversions have no HGVS name"),
    ("inv1", "inversion", False, "same"),
    ("", "large_deletion", False, "blank is the 'no variant' check's job"),
    (None, "missense", False, "blank is the 'no variant' check's job"),
    ("30105A>C", "other", True, "legacy Yoshitake genomic numbering"),
    ("6460C>T", "nonsense", True, "same"),
    ("31042-31051 del AAGTGGCTGG", "other", True, "not HGVS at all"),
    ("653A>C", "missense", True, "right position, missing the c. prefix"),
    ("g.30105A>C", "missense", True, "genomic, not cDNA"),
]

# (hgvs_p, should be flagged, why)
HGVS_P_CASES = [
    ("p.Arg75Ter", False, "three-letter"),
    ("p.R75*", False, "one-letter"),
    ("p.(Arg43Trp)", False, "bracketed"),
    ("p.Ala26Argfs*14", False, "frameshift"),
    ("", False, "splice and frameshift rows legitimately have none"),
    (None, False, "same"),
    ("Thr218Pro", True, "missing the p. prefix"),
    ("Arg29Ter", True, "same"),
    ("Arg-4Trp", True, "same, and mature-protein numbering"),
]


@pytest.mark.parametrize("hgvs_c,variant_type,flagged,why", HGVS_C_CASES)
def test_bad_hgvs_c(hgvs_c, variant_type, flagged, why):
    got = bad_hgvs_c(series(hgvs_c), series(variant_type)).iloc[0]
    assert bool(got) is flagged, f"{hgvs_c!r} ({why})"


@pytest.mark.parametrize("hgvs_p,flagged,why", HGVS_P_CASES)
def test_bad_hgvs_p(hgvs_p, flagged, why):
    got = bad_hgvs_p(series(hgvs_p)).iloc[0]
    assert bool(got) is flagged, f"{hgvs_p!r} ({why})"


def test_non_ascii_catches_the_pdf_arrow():
    """U+2192 instead of '>' is what copying out of a PDF produces."""
    c = series("c.223C>T", "30105A\u2192C", "c.127C>T")
    p = series("p.Arg75Ter", "Thr218Pro", "p.Arg43Trp")
    assert list(has_non_ascii(c, p)) == [False, True, False]


def test_non_ascii_checks_both_columns():
    c = series("c.223C>T", "c.127C>T")
    p = series("p.Arg75Ter", "p.Arg43\u2013Trp")   # en dash sneaking in
    assert list(has_non_ascii(c, p)) == [False, True]


def test_the_file_that_slipped_through():
    """The whole of NorthIndiaHB as first submitted should be flagged."""
    c = series("30105A>C", "6428G>A", "17689A>G", "6364C>T", "6460C>T")
    vt = series("", "", "", "", "")
    assert bad_hgvs_c(c, vt).all()


def test_a_good_file_is_not_flagged():
    """Rows taken from Radic2012.csv, which is the reference example."""
    c = series("c.88G>A", "c.252+2T>G", "c.-35G>A", "c.862_863delGA", None)
    p = series("p.Val30Ile", None, None, "p.Glu288Thrfs*22", "p.Val92_Asp131del")
    vt = series("missense", "splice", "other", "frameshift", "large_deletion")
    assert not bad_hgvs_c(c, vt).any()
    assert not bad_hgvs_p(p).any()
    assert not has_non_ascii(c, p).any()
from src.validation import bad_hgvs_c_p_mismatch, bad_variant_type


@pytest.mark.parametrize(
    "hgvs_c,hgvs_p,flagged",
    [
        ("c.223C>T", "p.Arg75Ter", False),
        ("c.224G>A", "p.Arg75His", False),
        ("c.223C>T", "p.Gly75Ter", True),
        ("c.223C>T", "p.Arg74Ter", True),
        ("c.223C>T", "p.Arg75Trp", False),
        ("c.223_224del", "p.Arg75fs", False),
        ("c.223+1G>A", None, False),
        ("c.223C>T", None, False),
    ],
)
def test_hgvs_c_p_consistency(hgvs_c, hgvs_p, flagged):
    result = bad_hgvs_c_p_mismatch(series(hgvs_c), series(hgvs_p))
    assert bool(result.iloc[0]) is flagged


def test_variant_type_validation():
    values = series("missense", "NONSENSE", "", "unknown", None)
    result = bad_variant_type(
        values,
        [
            "missense", "nonsense", "frameshift", "splice",
            "inframe_indel", "synonymous", "inversion",
            "large_deletion", "other",
        ],
    )
    assert list(result) == [False, False, False, True, False]
