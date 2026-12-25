"""Hyperparameter tuning with nested, grouped cross-validation (task NI-4).

    python -m src.tune --features data/processed/features_full_A.csv
    python -m src.tune --features data/processed/features_full_A.csv --models logreg xgboost --n-iter 10

Why nested: if we pick hyperparameters and report the score from the same folds, the
score is too optimistic. Here the OUTER folds only measure. The INNER folds, run inside
each outer training set, do the choosing. Both use StratifiedGroupKFold grouped by
variant, like src/train.py, so the same variant never sits on both sides of a split.

For every model and outer fold the script scores the tuned model next to the default
one on the same test fold, so the table shows directly whether tuning helped.

Output:
  results/tune_<tag>.csv          one row per model and outer fold
  results/best_params_<tag>.csv   parameters from a final search on all the data
where <tag> is the features file name [+ _missense].
"""
import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import loguniform, randint, uniform
from sklearn.base import clone
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import RandomizedSearchCV, StratifiedGroupKFold
from sklearn.utils.class_weight import compute_sample_weight

from src.config import RANDOM_STATE, RESULTS
from src.data_io import load_features
from src.models import NEEDS_SAMPLE_WEIGHT, get_models
from src.train import fit_model

# What to search, per model name in get_models(). Keys are parameters of the final
# estimator in the pipeline. Models not listed here (majority, rule baseline) have
# nothing to tune and are skipped.
SEARCH_SPACES = {
    "logreg": {"C": loguniform(1e-3, 1e2)},
    "random_forest": {
        "max_depth": [None, 5, 10, 20],
        "min_samples_leaf": randint(1, 10),
        "max_features": ["sqrt", "log2", 0.3, 0.5],
    },
    "xgboost": {
        "max_depth": randint(2, 8),
        "learning_rate": loguniform(0.01, 0.3),
        "n_estimators": randint(100, 500),
        "subsample": uniform(0.6, 0.4),
        "colsample_bytree": uniform(0.5, 0.5),
        "min_child_weight": randint(1, 10),
    },
    "svm": {"C": loguniform(1e-1, 1e2), "gamma": loguniform(1e-4, 1e-1)},
}


def plain(value):
    """numpy number -> ordinary Python number, so saved files read '0.07' not 'np.float64(0.07)'."""
    return value.item() if hasattr(value, "item") else value


def run_search(name, template, X, y, groups, inner_folds, n_iter):
    """Random search on (X, y); returns the fitted search (best model is refit on all of X)."""
    step = template.steps[-1][0]  # make_pipeline names the last step after its class
    space = {f"{step}__{param}": dist for param, dist in SEARCH_SPACES[name].items()}
    inner = StratifiedGroupKFold(n_splits=inner_folds, shuffle=True, random_state=RANDOM_STATE)
    search = RandomizedSearchCV(
        clone(template), space, n_iter=n_iter, scoring="f1_macro", cv=inner,
        random_state=RANDOM_STATE, refit=True,
        # random forest and xgboost already use every core themselves
        n_jobs=-1 if name in {"logreg", "svm"} else 1)
    fit_params = {}
    if name in NEEDS_SAMPLE_WEIGHT:  # xgboost has no class_weight option
        fit_params[f"{step}__sample_weight"] = compute_sample_weight("balanced", y)
    search.fit(X, y, groups=groups, **fit_params)
    return search


def main(features, missense_only, models, outer_folds, inner_folds, n_iter):
    df, X, y, groups, encoder = load_features(features, missense_only)
    templates = {n: m for n, m in get_models().items()
                 if n in SEARCH_SPACES and (not models or n in models)}
    if not templates:
        raise SystemExit(f"Nothing to tune. Choose from: {sorted(SEARCH_SPACES)}")
    print(f"{len(df)} rows, {X.shape[1]} features | tuning {list(templates)} | "
          f"{outer_folds} outer x {inner_folds} inner folds, {n_iter} candidates each")

    outer = StratifiedGroupKFold(n_splits=outer_folds, shuffle=True, random_state=RANDOM_STATE)
    rows = []
    for name, template in templates.items():
        for fold, (tr, te) in enumerate(outer.split(X, y, groups)):
            search = run_search(name, template, X.iloc[tr], y[tr], groups.iloc[tr],
                                inner_folds, n_iter)
            tuned = search.predict(X.iloc[te])
            default = fit_model(name, clone(template), X.iloc[tr], y[tr]).predict(X.iloc[te])
            rows.append({
                "model": name, "fold": fold,
                "default_macro_f1": f1_score(y[te], default, average="macro"),
                "tuned_macro_f1": f1_score(y[te], tuned, average="macro"),
                "default_balanced_acc": balanced_accuracy_score(y[te], default),
                "tuned_balanced_acc": balanced_accuracy_score(y[te], tuned),
                "inner_best_macro_f1": search.best_score_,
                "best_params": {k.split("__", 1)[1]: plain(v)
                                for k, v in search.best_params_.items()},
            })
        print(f"  done: {name}")

    res = pd.DataFrame(rows)
    summary = res.groupby("model")[["default_macro_f1", "tuned_macro_f1"]].agg(["mean", "std"]).round(3)
    print("\nNested-CV macro-F1 (outer folds):")
    print(summary)

    tag = Path(features).stem + ("_missense" if missense_only else "")
    res.round(4).to_csv(RESULTS / f"tune_{tag}.csv", index=False)

    # Final search on ALL the data: these are the parameters to use for the final runs.
    final = []
    for name, template in templates.items():
        search = run_search(name, template, X, y, groups, inner_folds, n_iter)
        for param, value in search.best_params_.items():
            final.append({"model": name, "param": param.split("__", 1)[1], "value": plain(value)})
    pd.DataFrame(final).to_csv(RESULTS / f"best_params_{tag}.csv", index=False)
    print(f"saved results/tune_{tag}.csv and results/best_params_{tag}.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--missense-only", action="store_true")
    ap.add_argument("--models", nargs="*", help="subset to tune, e.g. --models logreg xgboost")
    ap.add_argument("--outer-folds", type=int, default=5)
    ap.add_argument("--inner-folds", type=int, default=3)
    ap.add_argument("--n-iter", type=int, default=15, help="random-search candidates per fit")
    args = ap.parse_args()
    main(args.features, args.missense_only, args.models,
         args.outer_folds, args.inner_folds, args.n_iter)
