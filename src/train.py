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
from imblearn.over_sampling import SMOTE
from imblearn.pipeline import Pipeline as ImbPipeline
from src.config import RANDOM_STATE, RESULTS
from src.data_io import load_features
from src.models import NEEDS_SAMPLE_WEIGHT, get_models
from src.reporting import save_class_reports


def get_smote_neighbors(y):
    """Choose a valid SMOTE neighbor count for the training fold."""
    _, counts = np.unique(y, return_counts=True)
    min_count = counts.min()

    if min_count < 2:
        return None

    return min(5, int(min_count) - 1)


def fit_model(name, model, X, y, smote=False):
    smote_applied = False

    # Keep the rule and majority baselines unchanged.
    if smote and name not in {"variant_rule", "majority"}:
        neighbors = get_smote_neighbors(y)

        if neighbors is not None:
            steps = list(model.steps)
            model = ImbPipeline(
                steps[:-1] + [
                    ("smote", SMOTE(
                        random_state=RANDOM_STATE,
                        k_neighbors=neighbors,
                    ))
                ] + steps[-1:]
            )
            smote_applied = True
            # Avoid double-balancing when SMOTE is already balancing classes.
            final_estimator = model.steps[-1][1]
            if "class_weight" in final_estimator.get_params(deep=False):
                final_estimator.set_params(class_weight=None)

    if name in NEEDS_SAMPLE_WEIGHT and not smote_applied:
        step = model.steps[-1][0]
        model.fit(
            X, y,
            **{f"{step}__sample_weight": compute_sample_weight("balanced", y)}
        )
    else:
        model.fit(X, y)

    return model


def main(features, missense_only, folds, smote=False):
    df, X, y, groups, encoder = load_features(features, missense_only)
    print(f"{len(df)} rows, {X.shape[1]} features | class counts:",
          {str(c): int(n) for c, n in zip(encoder.classes_, pd.Series(y).value_counts().sort_index())})

    cv = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=RANDOM_STATE)
    rows = []
    oof = {}  # out-of-fold predictions per model, for the confusion matrices
    for name, template in get_models().items():
        true_all, pred_all = [], []
        for fold, (tr, te) in enumerate(cv.split(X, y, groups)):
            model = fit_model(
                name, clone(template), X.iloc[tr], y[tr], smote=smote
            )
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
    ap.add_argument(
        "--smote",
        action="store_true",
        help="Apply SMOTE to training folds only",
    )
    args = ap.parse_args()
    main(args.features, args.missense_only, args.folds, args.smote)