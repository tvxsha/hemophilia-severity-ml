"""Leave-one-region-out evaluation on Dataset B (objective O3).

    python -m src.loro --features data/processed/features_full_B.csv

For each region: train on every other region, test on this one. Variants that
also occur in the test region are removed from training to avoid leakage.
Output: results/loro_<features file name>.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import balanced_accuracy_score, f1_score

from src.config import MIN_REGION_RECORDS, RANDOM_STATE, RESULTS
from src.data_io import load_features
from src.models import get_models
from src.train import fit_model


def bootstrap_ci(y_true, y_pred, n=1000, seed=RANDOM_STATE):
    """95% confidence interval for macro-F1 on the test region (task T6.1a)."""
    rng = np.random.default_rng(seed)
    scores = []
    for _ in range(n):
        idx = rng.integers(0, len(y_true), len(y_true))
        scores.append(f1_score(y_true[idx], y_pred[idx], average="macro"))
    return np.percentile(scores, [2.5, 97.5])


def main(features):
    df, X, y, groups, encoder = load_features(features)
    df = df[df["region"].notna()]
    X, y, groups = X.loc[df.index], y[df.index], groups.loc[df.index]

    rows = []
    for region, test_df in df.groupby("region"):
        te = test_df.index
        if len(te) < MIN_REGION_RECORDS or pd.Series(y[te]).nunique() < 2:
            print(f"skip {region}: {len(te)} records, {pd.Series(y[te]).nunique()} classes")
            continue
        tr = df.index[(df["region"] != region) & (~groups.isin(groups.loc[te]))]
        for name, template in get_models().items():
            model = fit_model(name, clone(template), X.loc[tr], y[tr])
            pred = model.predict(X.loc[te])
            lo, hi = bootstrap_ci(y[te], pred)
            rows.append({"held_out": region, "model": name, "n_train": len(tr), "n_test": len(te),
                         "macro_f1": f1_score(y[te], pred, average="macro"),
                         "f1_ci_low": lo, "f1_ci_high": hi,
                         "balanced_acc": balanced_accuracy_score(y[te], pred)})
        print(f"  done: {region}")

    res = pd.DataFrame(rows).round(3)
    print(res.pivot(index="held_out", columns="model", values="macro_f1"))
    out = RESULTS / f"loro_{Path(features).stem}.csv"
    res.to_csv(out, index=False)
    print(f"saved {out.relative_to(RESULTS.parent)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    args = ap.parse_args()
    main(args.features)