"""SHAP summary plots for the Random Forest and XGBoost models (task PE-5).

    python -m src.explain --features data/processed/features_full_A.csv
    python -m src.explain --features data/processed/features_full_B.csv --models xgboost --top 20

SHAP gives every feature a score for every prediction: how much it pushed the model
towards or away from each severity class. Averaging the absolute scores over many
records says which features the model leans on most.

How it works: each model is fitted once on ALL labelled rows, using the same settings
and the same fitting code as src/train.py. SHAP is then computed on a random sample of
rows (--max-rows) because it is slow on big files.

Read the plots with care:
  * This explains what the fitted model uses. It does not measure how well the model
    predicts (that is src/train.py and src/loro.py), and it does not show causes.
  * Features that carry overlapping information (for example rel_position and the
    domain_* columns, since domains are defined by position) share the credit between them.
  * The two models use different units. Random Forest SHAP values are in probability
    (0 to 1); XGBoost SHAP values are in log-odds. Compare the ORDER of the features
    between models, not the size of the bars.

Output (<tag> is the features file name [+ _missense]):
  results/shap_<tag>_bar.png                      mean |SHAP| per feature, both models side by side
  results/shap_<tag>_<model>_beeswarm.png         one panel per severity class, per model (same features, same order in every panel)
  results/shap_importance_<tag>.csv               mean |SHAP| for every model, feature and class
"""
import argparse
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save images without opening a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap

from src.config import RANDOM_STATE, RESULTS
from src.data_io import load_features
from src.models import get_models
from src.train import fit_model

TREE_MODELS = ["random_forest", "xgboost"]
UNITS = {"random_forest": "probability", "xgboost": "log-odds"}
SEVERITY_COLORS = {"mild": "#4c9f50", "moderate": "#f0a030", "severe": "#c8372d"}


def shap_values_3d(explainer, X):
    """SHAP values as an array of shape (rows, features, classes).

    Older versions of shap return a list with one array per class; newer ones return
    one 3-D array. This hides the difference.
    """
    values = explainer.shap_values(X)
    if isinstance(values, list):
        values = np.stack(values, axis=-1)
    values = np.asarray(values)
    if values.ndim != 3:
        raise ValueError(f"expected one SHAP array per severity class, got shape {values.shape}")
    return values


def explain_model(model, X_sample, class_names):
    """`model` is already fitted. Returns (SHAP values, the sample as the classifier sees it,
    feature names, class names in the order of the SHAP array's last axis)."""
    prep = model[:-1]  # everything before the classifier (the imputer)
    final = model[-1]
    feature_names = list(prep.get_feature_names_out())
    Xs = pd.DataFrame(prep.transform(X_sample), columns=feature_names)
    values = shap_values_3d(shap.TreeExplainer(final), Xs)
    # the classifier's classes_ are the integer labels it saw; map them back to names
    names = [class_names[int(c)] for c in final.classes_]
    return values, Xs, feature_names, names


def importance_table(name, values, feature_names, class_names):
    """Long table: model, feature, severity class, mean |SHAP|."""
    mean_abs = np.abs(values).mean(axis=0)  # (features, classes)
    rows = []
    for j, feat in enumerate(feature_names):
        for k, cls in enumerate(class_names):
            rows.append({"model": name, "feature": feat, "severity": cls, "mean_abs_shap": mean_abs[j, k]})
    return pd.DataFrame(rows)


def shared_feature_order(values, top):
    """Column positions of the `top` features with the largest mean |SHAP| summed over
    all severity classes, biggest first. Every class panel uses this one order, so the
    mild, moderate and severe panels can be read side by side."""
    total = np.abs(values).mean(axis=0).sum(axis=1)  # one number per feature
    return np.argsort(-total, kind="stable")[:top]


def save_bar_plot(tables, top, tag):
    """One panel per model: top features, bars stacked by severity class."""
    fig, axes = plt.subplots(1, len(tables), figsize=(7.5 * len(tables), 0.38 * top + 2.2), squeeze=False)
    for ax, (name, table) in zip(axes[0], tables.items()):
        wide = table.pivot(index="feature", columns="severity", values="mean_abs_shap").fillna(0)
        wide = wide.loc[wide.sum(axis=1).sort_values(ascending=False).index[:top]].iloc[::-1]
        left = np.zeros(len(wide))
        for cls in wide.columns:
            ax.barh(wide.index, wide[cls], left=left, label=cls,
                    color=SEVERITY_COLORS.get(cls, "#999999"), edgecolor="white")
            left += wide[cls].to_numpy()
        ax.set_xlabel(f"mean |SHAP value|  ({UNITS[name]})")
        ax.set_title(name)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(title="severity class", frameon=False, loc="lower right")
    fig.suptitle("Which features the models use most (top %d)" % top)
    fig.tight_layout()
    out = RESULTS / f"shap_{tag}_bar.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def save_beeswarm_plot(name, values, Xs, feature_names, class_names, top, tag):
    """One beeswarm panel per severity class. Red dots = high feature value."""
    order = shared_feature_order(values, top)
    shown = [feature_names[i] for i in order]
    panels = []
    for k, cls in enumerate(class_names):
        # sort=False keeps the order we give; without it each panel would re-rank its own features
        shap.summary_plot(values[:, order, k], Xs.iloc[:, order], feature_names=shown,
                          max_display=len(order), sort=False, show=False)
        buf = BytesIO()
        plt.gcf().savefig(buf, format="png", dpi=130, bbox_inches="tight")
        plt.close("all")
        buf.seek(0)
        panels.append(plt.imread(buf))

    fig, axes = plt.subplots(1, len(panels), figsize=(8 * len(panels), 0.4 * top + 2.5), squeeze=False)
    for ax, img, cls in zip(axes[0], panels, class_names):
        ax.imshow(img)
        ax.set_title(f"{name}: pushes towards '{cls}'  ({UNITS[name]})")
        ax.axis("off")
    fig.tight_layout()
    out = RESULTS / f"shap_{tag}_{name}_beeswarm.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def main(features, missense_only, models, top, max_rows):
    df, X, y, groups, encoder = load_features(features, missense_only)
    tag = _tag(features, missense_only)
    class_names = list(encoder.classes_)
    print(f"{len(df)} rows, {X.shape[1]} features | class counts:",
          {str(c): int(n) for c, n in zip(class_names, pd.Series(y).value_counts().sort_index())})
    if "source" in df.columns and (df["source"] == "DUMMY").any():
        print("WARNING: this is FAKE random data. Use it to test the code, never to report findings.")

    sample_idx = X.sample(n=min(max_rows, len(X)), random_state=RANDOM_STATE).index
    X_sample = X.loc[sample_idx]
    print(f"fitting on all {len(X)} rows; SHAP computed on a sample of {len(X_sample)}")

    available = get_models()
    tables = {}
    saved = []
    for name in models:
        slow = "  (Random Forest is slow: expect a few minutes)" if name == "random_forest" else ""
        print(f"  explaining {name} ...{slow}", flush=True)
        model = fit_model(name, available[name], X, y)
        values, Xs, feature_names, names = explain_model(model, X_sample, class_names)
        tables[name] = importance_table(name, values, feature_names, names)
        saved.append(save_beeswarm_plot(name, values, Xs, feature_names, names, top, tag))

    saved.insert(0, save_bar_plot(tables, top, tag))
    pd.concat(tables.values()).to_csv(RESULTS / f"shap_importance_{tag}.csv", index=False)

    for name, table in tables.items():
        ranked = table.groupby("feature")["mean_abs_shap"].sum().sort_values(ascending=False)
        print(f"\nTop {min(top, 10)} features for {name} (summed over severity classes, {UNITS[name]}):")
        print(ranked.head(10).round(4).to_string())

    print()
    for path in saved + [RESULTS / f"shap_importance_{tag}.csv"]:
        print(f"saved results/{path.name}")


def _tag(features, missense_only):
    return Path(features).stem + ("_missense" if missense_only else "")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--missense-only", action="store_true")
    ap.add_argument("--models", nargs="+", choices=TREE_MODELS, default=TREE_MODELS)
    ap.add_argument("--top", type=int, default=15, help="how many features to show in the plots")
    ap.add_argument("--max-rows", type=int, default=500,
                    help="rows used to compute SHAP (a random sample). Random Forest SHAP is slow: time grows with this number")
    args = ap.parse_args()
    main(args.features, args.missense_only, args.models, args.top, args.max_rows)
