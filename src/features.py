"""Turn a master table (Dataset A or B) into model features.

    python -m src.features --input data/processed/dataset_A.csv --name A
    python -m src.features --input data/processed/dataset_B.csv --name B

Writes data/processed/features_basic_<name>.csv and features_full_<name>.csv.
Non-feature columns (record_id, hgvs_c, severity, region, source) are kept
so train.py / loro.py can group and label, but are never used as inputs.
"""
import argparse

import numpy as np
import pandas as pd

from src.config import DATA_PROCESSED, DATA_REF, PROTEIN_LENGTH, UNIPROT_ID, VARIANT_TYPES
from src.grantham import grantham_distance
from src.utils import parse_protein_change

META_COLS = ["record_id", "gene", "hgvs_c", "severity", "region", "source"]

# Kyte-Doolittle hydrophobicity
HYDRO = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
         "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
         "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
# Residue volume in cubic angstroms (Zamyatnin)
VOLUME = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8,
          "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6,
          "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8,
          "Y": 193.6, "V": 140.0}
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1}
AMINO_ACIDS = list(HYDRO)

# Format: (domain_name, start, end) in precursor numbering (same as HGVS p.).
# UniProt lists A3 as 1713-2040 and C1 as 2040-2188, so residue 2040 appears
# in both (NCBI CDD puts C1 at 2039-2188, overlapping further). We assign 2040
# to A3 and start C1 at 2041 so every residue has exactly one domain and
# domain_of does not depend on list order.
DOMAINS = {
    "F8": [
        ("A1", 20, 348),
        ("A2", 399, 730),
        ("B", 760, 1667),
        ("A3", 1713, 2040),
        ("C1", 2041, 2188),
        ("C2", 2193, 2345),
    ],
    "F9": [
        ("Gla", 47, 92),
        ("EGF1", 93, 129),
        ("EGF2", 130, 171),
        ("activation_peptide", 192, 226),
        ("peptidase_S1", 227, 459),
    ],
}
DOMAIN_NAMES = sorted({d for doms in DOMAINS.values() for d, _, _ in doms})


def domain_of(gene, pos):
    if pos is None or pd.isna(pos):
        return "none"
    for name, start, end in DOMAINS.get(gene, []):
        if start <= pos <= end:
            return name
    return "other"


def basic_features(df):
    parsed = [parse_protein_change(p) for p in df["hgvs_p"]]
    ref = pd.Series([r for r, _, _ in parsed], index=df.index)
    pos = pd.Series([p for _, p, _ in parsed], index=df.index, dtype="float")
    alt = pd.Series([a for _, _, a in parsed], index=df.index)

    out = pd.DataFrame(index=df.index)
    out["is_F8"] = (df["gene"] == "F8").astype(int)
    for vt in VARIANT_TYPES:
        out[f"vtype_{vt}"] = (df["variant_type"] == vt).astype(int)
    out["rel_position"] = pos / df["gene"].map(PROTEIN_LENGTH)
    for aa in AMINO_ACIDS:
        out[f"ref_{aa}"] = (ref == aa).astype(int)
        out[f"alt_{aa}"] = (alt == aa).astype(int)
    out["delta_hydro"] = alt.map(HYDRO) - ref.map(HYDRO)
    out["delta_volume"] = alt.map(VOLUME) - ref.map(VOLUME)
    out["delta_charge"] = alt.map(lambda a: CHARGE.get(a, 0)) - ref.map(lambda a: CHARGE.get(a, 0))
    out.loc[ref.isna() | alt.isna() | (alt == "*"), ["delta_hydro", "delta_volume", "delta_charge"]] = np.nan
    out["grantham_distance"] = [grantham_distance(r, a) for r, a in zip(ref, alt)]
    return out, pos, ref, alt


def biological_features(df, pos, ref, alt):
    out = pd.DataFrame(index=df.index)

    domains = [domain_of(g, p) for g, p in zip(df["gene"], pos)]
    for name in DOMAIN_NAMES + ["other", "none"]:
        out[f"domain_{name}"] = [int(d == name) for d in domains]

    # AlphaMissense (task T1.12 / T4.4): built by src/extract_alphamissense.py
    am_path = DATA_REF / "alphamissense_f8_f9.csv"
    out["am_score"] = np.nan
    if am_path.exists():
        am = pd.read_csv(am_path)
        key = df["gene"].map(UNIPROT_ID) + "_" + ref.fillna("") + pos.astype("Int64").astype(str) + alt.fillna("")
        lookup = dict(zip(am["uniprot_id"] + "_" + am["protein_variant"], am["am_pathogenicity"]))
        out["am_score"] = key.map(lookup)
    out["am_missing"] = out["am_score"].isna().astype(int)

    # Conservation (task T4.3): data/reference/conservation_f8_f9.csv with gene,position,conservation
    cons_path = DATA_REF / "conservation_f8_f9.csv"
    out["conservation"] = np.nan
    if cons_path.exists():
        cons = pd.read_csv(cons_path)
        lookup = {(g, int(p)): c for g, p, c in zip(cons["gene"], cons["position"], cons["conservation"])}
        out["conservation"] = [lookup.get((g, int(p))) if not pd.isna(p) else np.nan
                               for g, p in zip(df["gene"], pos)]
    return out


def main(input_path, name):
    df = pd.read_csv(input_path)
    basic, pos, ref, alt = basic_features(df)
    bio = biological_features(df, pos, ref, alt)
    meta = df.reindex(columns=META_COLS)

    pd.concat([meta, basic], axis=1).to_csv(DATA_PROCESSED / f"features_basic_{name}.csv", index=False)
    pd.concat([meta, basic, bio], axis=1).to_csv(DATA_PROCESSED / f"features_full_{name}.csv", index=False)
    print(f"{len(df)} rows | basic: {basic.shape[1]} features | full: {basic.shape[1] + bio.shape[1]} features")
    print(f"AlphaMissense matched: {bio['am_score'].notna().sum()} | conservation matched: {bio['conservation'].notna().sum()}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--name", required=True, help="suffix for output files, e.g. A, B or dummy")
    args = ap.parse_args()
    main(args.input, args.name)