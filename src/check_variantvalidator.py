"""MA-6: check a sample of Dataset A against VariantValidator.

    python -m src.check_variantvalidator
    python -m src.check_variantvalidator --n 100 --input data/processed/dataset_A.csv

Two things are checked for each sampled variant:

1. Does VariantValidator accept the cDNA description against our transcript?
   A rejection usually means legacy numbering survived into the dataset.
2. Does the protein change VariantValidator derives agree with our hgvs_p?
   This is the one that catches mature-protein numbering, which validates
   cleanly as cDNA and is still wrong: F9 mature + 46 = precursor, F8 + 19.

Every sampled row is written to docs/variantvalidator_check_<name>.csv with its
verdict, so disagreements can be handed back with evidence. It goes in docs/
rather than data/processed/ because it is an audit record rather than a
regenerable pipeline output: it depends on a live external service and on the
state of Dataset A at the time of the run, so re-running it later would not
reproduce the same file.
"""
import argparse
import json
import time
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

from src.config import DATA_PROCESSED, ROOT, RANDOM_STATE
from src.utils import parse_protein_change

DOCS = ROOT / "docs"
API = "https://rest.variantvalidator.org/VariantValidator/variantvalidator"
BUILD = "GRCh38"
# The transcripts the extraction guide tells everyone to validate against.
TRANSCRIPT = {"F8": "NM_000132.3", "F9": "NM_000133.4"}
PAUSE = 1.0  # VariantValidator is a free public service; do not hammer it.


def query(gene, hgvs_c):
    """Ask VariantValidator about one cDNA description."""
    transcript = TRANSCRIPT[gene]
    description = f"{transcript}:{hgvs_c}"
    url = f"{API}/{BUILD}/{urllib.parse.quote(description)}/{transcript}"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode())
    except urllib.error.HTTPError as e:
        return {"flag": "http_error", "_detail": f"HTTP {e.code}"}
    except Exception as e:  # network blip, timeout
        return {"flag": "request_failed", "_detail": str(e)}


def interpret(payload):
    """(verdict, vv_hgvs_c, vv_hgvs_p, note) for one response."""
    flag = payload.get("flag")
    if flag in {"http_error", "request_failed"}:
        return "not_checked", None, None, payload.get("_detail", flag)

    entries = {k: v for k, v in payload.items()
               if k not in {"flag", "metadata"} and isinstance(v, dict)}
    if not entries:
        return "rejected", None, None, "no variant returned"

    key, entry = next(iter(entries.items()))
    warnings = [w for w in entry.get("validation_warnings", []) if w]
    vv_c = entry.get("hgvs_transcript_variant") or None
    protein = entry.get("hgvs_predicted_protein_consequence") or {}
    vv_p = protein.get("tlr") or None

    if not vv_c:
        return "rejected", None, vv_p, "; ".join(warnings) or key
    return "accepted", vv_c, vv_p, "; ".join(warnings)


def protein_agrees(ours, theirs):
    """Compare two p. descriptions by (ref, position, alt), ignoring notation."""
    if not ours or not theirs:
        return None
    mine = parse_protein_change(ours)
    # VariantValidator returns "NP_000123.1:p.(Arg2016Trp)".
    yours = parse_protein_change(theirs.split(":")[-1])
    if mine[1] is None or yours[1] is None:
        return None
    return mine == yours


def main(input_path, n, name):
    df = pd.read_csv(input_path)
    df["hgvs_c"] = df["hgvs_c"].astype(str).str.strip()

    # Inversions and large deletions are carried in hgvs_c as free text
    # (inv22, inv1) and have no cDNA description to validate.
    checkable = df[df["hgvs_c"].str.startswith("c.")].copy()
    skipped = len(df) - len(checkable)
    if checkable.empty:
        raise SystemExit(f"no rows in {input_path} have a c. description")

    sample = checkable.sample(n=min(n, len(checkable)), random_state=RANDOM_STATE)
    print(f"{input_path}: {len(df)} rows, {skipped} without a c. description, "
          f"checking {len(sample)}\n{'=' * 70}")

    rows = []
    for i, (_, r) in enumerate(sample.iterrows(), 1):
        payload = query(r["gene"], r["hgvs_c"])
        verdict, vv_c, vv_p, note = interpret(payload)
        agrees = protein_agrees(r.get("hgvs_p"), vv_p) if verdict == "accepted" else None
        rows.append({
            "record_id": r.get("record_id"),
            "gene": r["gene"],
            "hgvs_c": r["hgvs_c"],
            "hgvs_p": r.get("hgvs_p"),
            "verdict": verdict,
            "vv_hgvs_c": vv_c,
            "vv_hgvs_p": vv_p,
            "protein_agrees": agrees,
            "note": note,
        })
        mark = {"accepted": ".", "rejected": "R", "not_checked": "?"}[verdict]
        if agrees is False:
            mark = "P"
        print(mark, end="", flush=True)
        if i % 50 == 0:
            print(f"  {i}")
        time.sleep(PAUSE)
    print()

    out = pd.DataFrame(rows)
    counts = out["verdict"].value_counts()
    print(f"\n{'-' * 70}")
    for verdict in ("accepted", "rejected", "not_checked"):
        print(f"  {verdict:12} {counts.get(verdict, 0)}")

    rejected = out[out["verdict"] == "rejected"]
    if not rejected.empty:
        print(f"\n{len(rejected)} rejected by VariantValidator:")
        for _, r in rejected.head(10).iterrows():
            print(f"  {r['gene']} {r['hgvs_c']}  {r['note'][:90]}")

    mismatched = out[out["protein_agrees"] == False]  # noqa: E712
    if not mismatched.empty:
        print(f"\n{len(mismatched)} accepted as cDNA but the protein change disagrees:")
        for _, r in mismatched.head(10).iterrows():
            print(f"  {r['gene']} {r['hgvs_c']}  ours {r['hgvs_p']}  theirs {r['vv_hgvs_p']}")

    if rejected.empty and mismatched.empty:
        print("\nno problems found in this sample.")

    path = DOCS / f"variantvalidator_check_{name}.csv"
    out.to_csv(path, index=False)
    print(f"\nwritten to {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(DATA_PROCESSED / "dataset_A.csv"))
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--name", default="A")
    args = ap.parse_args()
    main(args.input, args.n, args.name)
