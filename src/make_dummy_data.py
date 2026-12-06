"""Make a FAKE master table so the pipeline can be built and tested before real data exists.

    python -m src.make_dummy_data

Output: data/processed/dummy_master.csv. The rows are random: never report results from it.
"""
import numpy as np
import pandas as pd

from src.config import DATA_PROCESSED, MASTER_COLUMNS, PROTEIN_LENGTH, RANDOM_STATE
from src.utils import THREE_TO_ONE

ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items() if v != "*"}
REGIONS = ["Europe", "North America", "South Asia", "East Asia", "West Asia"]


def main(n=1200):
    rng = np.random.default_rng(RANDOM_STATE)
    rows = []
    for i in range(n):
        gene = rng.choice(["F8", "F9"], p=[0.75, 0.25])
        pos = int(rng.integers(20, PROTEIN_LENGTH[gene]))
        kind = rng.choice(["missense", "nonsense", "inversion", "frameshift"], p=[0.7, 0.12, 0.1, 0.08])
        ref = ONE_TO_THREE[rng.choice(list(ONE_TO_THREE))]
        if kind == "missense":
            alt = ONE_TO_THREE[rng.choice(list(ONE_TO_THREE))]
            hgvs_c, hgvs_p = f"c.{pos * 3}A>G", f"p.{ref}{pos}{alt}"
            severity = rng.choice(["mild", "moderate", "severe"], p=[0.45, 0.2, 0.35])
        elif kind == "nonsense":
            hgvs_c, hgvs_p = f"c.{pos * 3}C>T", f"p.{ref}{pos}*"
            severity = rng.choice(["moderate", "severe"], p=[0.1, 0.9])
        elif kind == "frameshift":
            hgvs_c, hgvs_p = f"c.{pos * 3}del", f"p.{ref}{pos}fs"
            severity = "severe"
        else:
            hgvs_c, hgvs_p, gene = "inv22", np.nan, "F8"
            severity = "severe"
        rows.append({
            "record_id": f"D{i:05d}", "gene": gene, "hgvs_c": hgvs_c, "hgvs_p": hgvs_p,
            "variant_type": kind, "factor_level_pct": np.nan, "severity": severity,
            "country": np.nan, "region": rng.choice(REGIONS, p=[0.4, 0.25, 0.15, 0.1, 0.1]),
            "source": "DUMMY", "reference": "not real data",
        })
    df = pd.DataFrame(rows, columns=MASTER_COLUMNS)
    out = DATA_PROCESSED / "dummy_master.csv"
    df.to_csv(out, index=False)
    print(f"wrote {len(df)} fake rows -> {out}")


if __name__ == "__main__":
    main()