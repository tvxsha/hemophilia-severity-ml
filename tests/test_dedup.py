import pandas as pd
import pytest

from src.clean_papers import cross_paper_duplicate_masks


def make_df(rows):
    return pd.DataFrame(rows)


def test_preserves_multiple_patients_with_same_variant_in_one_paper():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert not duplicate.any()
    assert not conflict.any()


def test_flags_cross_paper_duplicate_and_keeps_first_paper():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperB.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert duplicate.tolist() == [False, True]
    assert not conflict.any()


def test_normalises_gene_and_country_before_comparing():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": " f8 ", "hgvs_c": "c.100A>G", "country": " INDIA ",
         "file": "PaperB.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert duplicate.tolist() == [False, True]
    assert not conflict.any()


def test_different_gene_or_country_is_not_duplicate():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": "F9", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperB.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "Japan",
         "file": "PaperC.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert not duplicate.any()
    assert not conflict.any()


def test_missing_key_values_are_not_grouped():
    df = make_df([
        {"gene": "F8", "hgvs_c": None, "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": None, "country": "India",
         "file": "PaperB.csv", "severity": "severe"},
        {"gene": None, "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert not duplicate.any()
    assert not conflict.any()


def test_severity_conflict_flags_all_rows_in_cross_paper_group():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperB.csv", "severity": "mild"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert not duplicate.any()
    assert conflict.tolist() == [True, True]


def test_accepts_source_column_when_file_column_is_absent():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "source": "PaperA.csv", "severity": "severe"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "source": "PaperB.csv", "severity": "severe"},
    ])

    duplicate, conflict = cross_paper_duplicate_masks(df)

    assert duplicate.tolist() == [False, True]
    assert not conflict.any()


def test_requires_paper_column():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India"},
    ])

    with pytest.raises(ValueError, match="file.*source"):
        cross_paper_duplicate_masks(df)
