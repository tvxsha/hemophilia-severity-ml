import pandas as pd
import pytest

from src.clean_papers import cross_paper_variant_overlap_mask


def make_df(rows):
    return pd.DataFrame(rows)


def test_same_variant_within_one_paper_is_not_overlap():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "mild"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "severe"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [False, False]


def test_same_variant_across_papers_is_reported_regardless_of_severity():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv", "severity": "mild"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperB.csv", "severity": "severe"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [True, True]


def test_normalises_gene_and_country():
    df = make_df([
        {"gene": "f8", "hgvs_c": "c.100A>G", "country": " INDIA ",
         "file": "PaperA.csv"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "india",
         "file": "PaperB.csv"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [True, True]


def test_different_gene_or_country_is_not_overlap():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperA.csv"},
        {"gene": "F9", "hgvs_c": "c.100A>G", "country": "India",
         "file": "PaperB.csv"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "Nepal",
         "file": "PaperC.csv"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [False, False, False]


def test_missing_key_values_are_not_grouped():
    df = make_df([
        {"gene": "F8", "hgvs_c": None, "country": "India",
         "file": "PaperA.csv"},
        {"gene": "F8", "hgvs_c": None, "country": "India",
         "file": "PaperB.csv"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [False, False]


def test_accepts_source_column_when_file_is_absent():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "source": "PaperA"},
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India",
         "source": "PaperB"},
    ])

    result = cross_paper_variant_overlap_mask(df)

    assert result.tolist() == [True, True]


def test_requires_paper_column():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "country": "India"},
    ])

    with pytest.raises(ValueError, match="file.*source"):
        cross_paper_variant_overlap_mask(df)


def test_requires_variant_columns():
    df = make_df([
        {"gene": "F8", "hgvs_c": "c.100A>G", "file": "PaperA.csv"},
    ])

    with pytest.raises(ValueError, match="country"):
        cross_paper_variant_overlap_mask(df)


def test_build_reports_overlap_without_removing_patient_records(tmp_path, monkeypatch):
    import src.clean_papers as clean_papers

    output_dir = tmp_path / "processed"
    output_dir.mkdir()

    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    pd.DataFrame([
        {"country": "india", "region": "South Asia"},
    ]).to_csv(reference_dir / "region_map.csv", index=False)

    df = pd.DataFrame([
        {
            "record_id": "P1-001",
            "gene": "F8",
            "hgvs_c": "c.101A>G",
            "hgvs_p": "p.Lys34Arg",
            "variant_type": "missense",
            "factor_level_pct": "",
            "severity": "mild",
            "country": "India",
            "region": "South Asia",
            "source": "Paper A",
            "reference": "Reference A",
            "file": "PaperA.csv",
        },
        {
            "record_id": "P2-001",
            "gene": "F8",
            "hgvs_c": "c.101A>G",
            "hgvs_p": "p.Lys34Arg",
            "variant_type": "missense",
            "factor_level_pct": "",
            "severity": "severe",
            "country": "India",
            "region": "South Asia",
            "source": "Paper B",
            "reference": "Reference B",
            "file": "PaperB.csv",
        },
    ])

    monkeypatch.setattr(clean_papers, "load_papers", lambda: df.copy())
    monkeypatch.setattr(clean_papers, "DATA_REF", reference_dir)
    monkeypatch.setattr(clean_papers, "DATA_PROCESSED", output_dir)

    clean_papers.build()

    dataset = pd.read_csv(output_dir / "dataset_B.csv")
    overlaps = pd.read_csv(output_dir / "dataset_B_overlap_candidates.csv")

    assert set(dataset["record_id"]) == {"P1-001", "P2-001"}
    assert set(overlaps["record_id"]) == {"P1-001", "P2-001"}
