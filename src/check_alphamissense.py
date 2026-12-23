"""TV-8: how much of Dataset A does AlphaMissense actually cover?

    python -m src.check_alphamissense
    python -m src.check_alphamissense --input data/processed/dataset_B.csv --name B

Uses the same lookup key as src/features.py, so the number it prints is the
coverage the model will really get, not an estimate. Every missing row is
written to data/processed/alphamissense_misses_<name>.csv with the reason, so
a low number can be acted on instead of just noted.
"""
import argparse
import re
from collections import defaultdict

import pandas as pd

from src.config import DATA_PROCESSED, DATA_REF, PROTEIN_LENGTH, UNIPROT_ID
from src.utils import parse_protein_change

TARGET = 0.90
AM_PATH = DATA_REF / "alphamissense_f8_f9.csv"
# AlphaMissense writes substitutions in one-letter code, e.g. R2016W.
AM_VARIANT = re.compile(r"([A-Z])(\d+)([A-Z])$")


def load_alphamissense():
    if not AM_PATH.exists():
        raise SystemExit(f"{AM_PATH} is missing. Run `python -m src.extract_alphamissense` first.")
    am = pd.read_csv(AM_PATH)
    keys = set()
    at_position = defaultdict(set)
    for uid, variant in zip(am["uniprot_id"], am["protein_variant"]):
        m = AM_VARIANT.fullmatch(str(variant).strip())
        if not m:
            continue
        ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        keys.add(f"{uid}_{ref}{pos}{alt}")
        at_position[(uid, pos)].add(ref)
    return keys, at_position


def miss_reason(gene, ref, pos, alt, at_position):
    """Why a missense row got no score. The reason is the useful part."""
    if pos is None:
        return "protein change could not be parsed"
    length = PROTEIN_LENGTH[gene]
    if not 1 <= pos <= length:
        return f"position outside the protein (1-{length})"
    refs_here = at_position.get((UNIPROT_ID[gene], pos))
    if not refs_here:
        return "position absent from AlphaMissense"
    if ref not in refs_here:
        return f"reference residue disagrees (AlphaMissense has {'/'.join(sorted(refs_here))})"
    return "that substitution is not listed at this position"


def main(input_path, name):
    df = pd.read_csv(input_path)
    keys, at_position = load_alphamissense()

    missense = df[df["variant_type"] == "missense"].copy()
    if missense.empty:
        raise SystemExit(f"No rows with variant_type == 'missense' in {input_path}")

    # Build the keys from the parsed tuples, not from DataFrame columns: a
    # column holding ints and Nones becomes float64, and f"{2016.0}" would
    # never match "R2016W".
    parsed = [parse_protein_change(p) for p in missense["hgvs_p"]]
    matched, reasons = [], []
    for gene, (ref, pos, alt) in zip(missense["gene"], parsed):
        key = None if (ref is None or pos is None or alt is None) else f"{UNIPROT_ID[gene]}_{ref}{pos}{alt}"
        hit = key is not None and key in keys
        matched.append(hit)
        reasons.append(None if hit else miss_reason(gene, ref, pos, alt, at_position))

    missense["ref"] = [r for r, _, _ in parsed]
    missense["pos"] = pd.array([p for _, p, _ in parsed], dtype="Int64")
    missense["alt"] = [a for _, _, a in parsed]
    missense["matched"] = matched
    missense["reason"] = reasons

    print(f"{input_path}\n{'=' * 60}")
    overall_n = overall_hit = 0
    for gene, group in missense.groupby("gene"):
        hit = int(group["matched"].sum())
        n = len(group)
        overall_n += n
        overall_hit += hit
        print(f"{gene} ({UNIPROT_ID[gene]}): {hit}/{n} missense rows scored  ({hit / n:.1%})")
    print(f"{'-' * 60}\noverall: {overall_hit}/{overall_n} ({overall_hit / overall_n:.1%}), "
          f"target {TARGET:.0%} -> {'PASS' if overall_hit / overall_n >= TARGET else 'FAIL'}")

    misses = missense[~missense["matched"]].copy()
    if misses.empty:
        print("\nevery missense row was scored.")
        return

    print(f"\n{len(misses)} missing, by reason:")
    for reason, count in misses["reason"].value_counts().items():
        print(f"  {count:5}  {reason}")
        example = misses[misses["reason"] == reason].iloc[0]
        print(f"         e.g. {example['gene']} {example['hgvs_c']} {example['hgvs_p']}")

    out = DATA_PROCESSED / f"alphamissense_misses_{name}.csv"
    misses[["record_id", "gene", "hgvs_c", "hgvs_p", "ref", "pos", "alt", "reason"]].to_csv(out, index=False)
    print(f"\nwritten to {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(DATA_PROCESSED / "dataset_A.csv"))
    ap.add_argument("--name", default="A", help="suffix for the misses file")
    args = ap.parse_args()
    main(args.input, args.name)