"""Build Dataset A (pooled, variant-level) from the CDC CHAMP (F8) and CHBMP (F9) Excel files.

Step 1 - look at the real column names first:
    python -m src.clean_cdc --inspect

Step 2 - fill COLUMN_MAP below with those names, then run:
    python -m src.clean_cdc

Input:  data/raw/cdc/CHAMP.xlsx and data/raw/cdc/CHBMP.xlsx (download from
        https://www.cdc.gov/hemophilia/mutation-project)
Output: data/processed/dataset_A.csv
"""
import argparse

import numpy as np
import pandas as pd

from src.config import DATA_PROCESSED, DATA_RAW, MASTER_COLUMNS
from src.utils import normalise_severity

CDC_DIR = DATA_RAW / "cdc"
FILES = {"F8": CDC_DIR / "CHAMP.xlsx", "F9": CDC_DIR / "CHBMP.xlsx"}

# The real data is on one sheet per file, not the first sheet (that is a table of contents).
SHEETS = {"F8": "CHAMP Variant List", "F9": "CHBMP Variant List"}

# CHAMP and CHBMP name their columns differently, so each gene has its own map.
# Header text is matched after collapsing line breaks and extra spaces.
COLUMN_MAP = {
    "F8": {
        "HGVS cDNA": "hgvs_c",
        "HGVS Protein": "hgvs_p",
        "Reported Clinical Severity": "severity",
        "Reference Number": "reference",
        "Variant Type": "cdc_variant_type",
        "Mechanism": "cdc_mechanism",
    },
    "F9": {
        "HGVS cDNA Name": "hgvs_c",
        "HGVS Protein Name": "hgvs_p",
        "Reported Severity": "severity",
        "Reference Number": "reference",
        "Variant Type": "cdc_variant_type",
        "Mechanism": "cdc_mechanism",
    },
}

def inspect():
    for gene, path in FILES.items():
        if not path.exists():
            print(f"[{gene}] missing: {path}")
            continue
        sheets = pd.read_excel(path, sheet_name=None, nrows=5)
        for name, df in sheets.items():
            print(f"\n[{gene}] {path.name} | sheet '{name}'")
            print("columns:", list(df.columns))
            print(df.head(3).to_string())

def cdc_variant_type(vtype, mechanism):
    """Map the CDC's own curated 'Variant Type' (+ 'Mechanism') to our VARIANT_TYPES.

    The CDC spells the same category differently ("Frameshift" / "frameshift",
    "Structure" / "structural"), so compare lower-case.
    """
    v = " ".join(str(vtype).split()).lower()
    m = " ".join(str(mechanism).split()).lower()
    if v.startswith("large"):  # >50 bp
        if "inversion" in m:
            return "inversion"
        if "deletion" in m:
            return "large_deletion"
        return "other"  # large duplication / insertion: not a deletion
    for prefix, label in [("missense", "missense"), ("nonsense", "nonsense"),
                          ("frameshift", "frameshift"), ("splice", "splice"),
                          ("small", "inframe_indel"), ("synonymous", "synonymous")]:
        if v.startswith(prefix):
            return label
    return "other"  # promoter, 5'UTR, 3'UTR


def load_gene(gene, path):
    df = pd.read_excel(path, sheet_name=SHEETS[gene])
    df.columns = [" ".join(str(c).split()) for c in df.columns]
    wanted = COLUMN_MAP[gene]
    absent = [c for c in wanted if c not in df.columns]
    if absent:
        raise SystemExit(f"[{gene}] columns not found: {absent}\nFound: {list(df.columns)}")
    df = df.rename(columns=wanted)[list(wanted.values())]
    df["gene"] = gene
    return df

def majority_label(group):
    """One label per variant: the most common one; ties are dropped (NaN)."""
    counts = group.value_counts()
    if counts.empty or (len(counts) > 1 and counts.iloc[0] == counts.iloc[1]):
        return np.nan
    return counts.index[0]


def build():
    frames = [load_gene(g, p) for g, p in FILES.items() if p.exists()]
    if not frames:
        raise SystemExit(f"No CDC files found in {CDC_DIR}")
    df = pd.concat(frames, ignore_index=True)
    df = df.dropna(subset=["hgvs_c"])

    df["hgvs_c"] = df["hgvs_c"].astype(str).str.strip()
    df["reference"] = df["reference"].astype(str)
    df["severity"] = df["severity"].map(normalise_severity)
    df["variant_type"] = [cdc_variant_type(v, m)
                          for v, m in zip(df["cdc_variant_type"], df["cdc_mechanism"])]

    before = len(df)
    labels = df.groupby(["gene", "hgvs_c"])["severity"].agg(majority_label)
    df = df.drop_duplicates(["gene", "hgvs_c"]).set_index(["gene", "hgvs_c"])
    df["severity"] = labels
    df = df.reset_index().dropna(subset=["severity"])

    df["source"] = np.where(df["gene"] == "F8", "CHAMP", "CHBMP")
    df["factor_level_pct"] = np.nan
    df["country"] = np.nan
    df["region"] = np.nan
    df["record_id"] = [f"A{i:05d}" for i in range(1, len(df) + 1)]
    df = df[MASTER_COLUMNS]

    out = DATA_PROCESSED / "dataset_A.csv"
    df.to_csv(out, index=False)
    print(f"rows read: {before} | unique labelled variants: {len(df)} -> {out}")
    print(df.groupby(["gene", "severity"]).size().unstack(fill_value=0))
    print(df["variant_type"].value_counts())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inspect", action="store_true", help="print sheets and columns, then stop")
    args = ap.parse_args()
    inspect() if args.inspect else build()