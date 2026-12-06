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
from src.utils import infer_variant_type, normalise_severity

CDC_DIR = DATA_RAW / "cdc"
FILES = {"F8": CDC_DIR / "CHAMP.xlsx", "F9": CDC_DIR / "CHBMP.xlsx"}

# TODO (task T1.1): replace each "TODO" with the exact column name printed by --inspect.
# If CHAMP and CHBMP use different names, split this into one map per gene.
COLUMN_MAP = {
    "TODO_hgvs_c": "hgvs_c",        # cDNA change, e.g. c.6046C>T
    "TODO_hgvs_p": "hgvs_p",        # protein change, e.g. p.Arg2016Trp
    "TODO_severity": "severity",    # reported severity (mild / moderate / severe)
    "TODO_reference": "reference",  # first-report reference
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


def load_gene(gene, path, sheet=0):
    missing = [k for k in COLUMN_MAP if k.startswith("TODO")]
    if missing:
        raise SystemExit("Fill COLUMN_MAP in src/clean_cdc.py first (run with --inspect).")
    df = pd.read_excel(path, sheet_name=sheet)
    df = df.rename(columns=COLUMN_MAP)[list(COLUMN_MAP.values())]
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

    df["hgvs_c"] = df["hgvs_c"].astype(str).str.strip()
    df["severity"] = df["severity"].map(normalise_severity)
    df["variant_type"] = [infer_variant_type(c, p) for c, p in zip(df["hgvs_c"], df["hgvs_p"])]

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