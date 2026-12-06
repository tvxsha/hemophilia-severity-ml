"""Compare all models with stratified 5-fold CV grouped by variant (objective O2).

    python -m src.train --features data/processed/features_full_A.csv
    python -m src.train --features data/processed/features_basic_A.csv --missense-only

Output: results/cv_<tag>.csv, plus confusion matrices and per-class recall
(see src/reporting.py), where <tag> is the features file name [+ _missense].
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.utils.class_weight import compute_sample_weight

from src.config import RANDOM_STATE, RESULTS
from src.data_io import load_features
from src.models import NEEDS_SAMPLE_WEIGHT, get_models
from src.reporting import save_class_reports


def fit_model(name, model, X, y):
    if name in NEEDS_SAMPLE_WEIGHT:
        step = model.steps[-1][0]
        model.fit(X, y, **{f"{step}__sample_weight": compute_sample_weight("balanced", y)})
    else:
        model.fit(X, y)
    return model


def main(features, missense_only, folds):
    df, X, y, groups, encoder = load_features(features, missense_only)
    print(f"{len(df)} rows, {X.shape[1]} features | class counts:",
          {str(c): int(n) for c, n in zip(encoder.classes_, pd.Series(y).value_counts().sort_index())})

    cv = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=RANDOM_STATE)
    rows = []
    oof = {}  # out-of-fold predictions per model, for the confusion matrices
    for name, template in get_models().items():
        true_all, pred_all = [], []
        for fold, (tr, te) in enumerate(cv.split(X, y, groups)):
            model = fit_model(name, clone(template), X.iloc[tr], y[tr])
            pred = model.predict(X.iloc[te])
            rows.append({"model": name, "fold": fold,
                         "macro_f1": f1_score(y[te], pred, average="macro"),
                         "balanced_acc": balanced_accuracy_score(y[te], pred)})
            true_all.append(y[te])
            pred_all.append(pred)
        oof[name] = (np.concatenate(true_all), np.concatenate(pred_all))
        print(f"  done: {name}")

    res = pd.DataFrame(rows)
    summary = res.groupby("model")[["macro_f1", "balanced_acc"]].agg(["mean", "std"]).round(3)
    summary = summary.sort_values(("macro_f1", "mean"), ascending=False)
    print(summary)

    tag = Path(features).stem + ("_missense" if missense_only else "")
    res.to_csv(RESULTS / f"cv_{tag}.csv", index=False)
    print(f"saved results/cv_{tag}.csv")

    save_class_reports(oof, list(encoder.classes_), tag)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--missense-only", action="store_true")
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()
    main(args.features, args.missense_only, args.folds)