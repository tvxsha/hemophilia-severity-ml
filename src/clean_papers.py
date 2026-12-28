"""Build Dataset B (patient-level, region-labelled) from the per-paper CSVs.

Each team member saves one CSV per paper in data/raw/papers/, copied from
templates/paper_extraction_template.csv (one row per patient).

    python -m src.clean_papers

Output: data/processed/dataset_B.csv and data/processed/dataset_B_problems.csv
"""
import pandas as pd

from src.config import (DATA_PAPERS, DATA_PROCESSED, DATA_REF, MASTER_COLUMNS,
                        REGIONS, SEVERITY_LEVELS, VARIANT_TYPES)
from src.utils import (infer_variant_type, normalise_severity, parse_factor_level,
                       severity_from_level)

from src.validation import bad_hgvs_c, bad_hgvs_p, has_non_ascii

def cross_paper_duplicate_masks(df):
    """Return masks for cross-paper duplicate keys and severity conflicts.

    The RA-3 key is gene + hgvs_c + country. Repeated patients within one
    paper are preserved. Missing key components are not grouped.
    """
    required = {"gene", "hgvs_c", "country"}
    if not required.issubset(df.columns):
        raise ValueError(f"DataFrame must contain {sorted(required)}")

    paper_col = "file" if "file" in df.columns else "source"
    if paper_col not in df.columns:
        raise ValueError("DataFrame must contain a 'file' or 'source' column")

    duplicate = pd.Series(False, index=df.index)
    conflict = pd.Series(False, index=df.index)

    keys = df[["gene", "hgvs_c", "country"]].copy()
    keys["gene"] = keys["gene"].astype("string").str.strip().str.upper()
    keys["hgvs_c"] = keys["hgvs_c"].astype("string").str.strip()
    keys["country"] = keys["country"].astype("string").str.strip().str.casefold()

    valid = keys.notna().all(axis=1) & keys.ne("").all(axis=1)
    work = df.loc[valid].copy()

    if work.empty:
        return duplicate, conflict

    work["_gene_key"] = keys.loc[valid, "gene"]
    work["_hgvs_key"] = keys.loc[valid, "hgvs_c"]
    work["_country_key"] = keys.loc[valid, "country"]
    work["_paper_key"] = work[paper_col].astype("string").str.strip()
    work = work[work["_paper_key"].notna() & work["_paper_key"].ne("")]

    group_cols = ["_gene_key", "_hgvs_key", "_country_key"]

    for _, group in work.groupby(group_cols, sort=False, dropna=False):
        if group["_paper_key"].nunique(dropna=True) < 2:
            continue

        severities = (
            group["severity"].astype("string").str.strip().str.casefold().dropna().unique()
            if "severity" in group.columns else []
        )

        if len(severities) > 1:
            conflict.loc[group.index] = True
        else:
            first_paper = group["_paper_key"].iloc[0]
            duplicate.loc[
                group.index[group["_paper_key"] != first_paper]
            ] = True

    return duplicate, conflict

def load_papers():
    files = sorted(DATA_PAPERS.glob("*.csv"))
    if not files:
        raise SystemExit(f"No paper CSVs in {DATA_PAPERS}")
    frames = []
    for f in files:
        df = pd.read_csv(f, dtype=str)
        missing = set(MASTER_COLUMNS) - set(df.columns)
        if missing:
            raise SystemExit(f"{f.name} is missing columns: {sorted(missing)}")
        df["file"] = f.name
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def build():
    df = load_papers()
    region_map = pd.read_csv(DATA_REF / "region_map.csv")
    country_to_region = dict(zip(region_map["country"].str.lower(), region_map["region"]))

    df["gene"] = df["gene"].str.strip().str.upper()
    df["factor_level_pct"] = df["factor_level_pct"].map(parse_factor_level)

    # Severity: a measured factor level wins over the written label.
    from_level = df["factor_level_pct"].map(severity_from_level)
    df["severity"] = from_level.fillna(df["severity"].map(normalise_severity))

    # Variant type: keep what the extractor wrote, else infer it from HGVS.
    vt = df["variant_type"].str.strip().str.lower()
    inferred = pd.Series([infer_variant_type(c, p) for c, p in zip(df["hgvs_c"], df["hgvs_p"])],
                         index=df.index)
    df["variant_type"] = vt.where(vt.isin(VARIANT_TYPES), inferred)

    # Region: keep what was written, else map from the country.
    df["region"] = df["region"].where(df["region"].isin(REGIONS),
                                      df["country"].str.strip().str.lower().map(country_to_region))
    duplicate_mask, severity_conflict_mask = cross_paper_duplicate_masks(df)

    problems = []
    checks = {
        "gene not F8/F9": ~df["gene"].isin(["F8", "F9"]),
        "no severity": ~df["severity"].isin(SEVERITY_LEVELS),
        "no region (add country to region_map.csv)": df["region"].isna(),
        "no variant (hgvs_c empty and not inversion/large deletion)":
            df["hgvs_c"].isna() & ~df["variant_type"].isin(["inversion", "large_deletion"]),
        "duplicate record_id": df["record_id"].duplicated(keep=False),
        "cross-paper duplicate (same gene + hgvs_c + country)": duplicate_mask,
        "cross-paper variant has conflicting severity labels": severity_conflict_mask,
        "hgvs_c is not HGVS cDNA (must start with 'c.') - see docs/extraction_guide.md":
            bad_hgvs_c(df["hgvs_c"], df["variant_type"]),
        "hgvs_p is missing the 'p.' prefix - see docs/extraction_guide.md":
            bad_hgvs_p(df["hgvs_p"]),
        "non-ASCII character in hgvs_c or hgvs_p (use '>' not the arrow)":
            has_non_ascii(df["hgvs_c"], df["hgvs_p"]),
    }
    for reason, mask in checks.items():
        bad = df[mask].assign(problem=reason)
        problems.append(bad)
    problems = pd.concat(problems)

    ok = df.drop(index=problems.index.unique())
    ok[MASTER_COLUMNS].to_csv(DATA_PROCESSED / "dataset_B.csv", index=False)
    problems[["file", "record_id", "problem"]].to_csv(DATA_PROCESSED / "dataset_B_problems.csv", index=False)

    print(f"records: {len(df)} | clean: {len(ok)} | with problems: {problems.index.nunique()}")
    if len(problems):
        print("see data/processed/dataset_B_problems.csv")
    print(ok.groupby(["region", "severity"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    build()
