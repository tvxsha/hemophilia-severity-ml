"""Result charts (task PE-6). They only read result files; nothing is trained here.

    python -m src.plots --loro results/loro_features_full_B.csv
    python -m src.plots --basic results/cv_features_basic_A.csv --full results/cv_features_full_A.csv
    python -m src.plots --loro results/loro_features_full_B.csv --basic ... --full ...   (all at once)

1. Per-region chart (needs the file written by src.loro).
   Leave-one-region-out: one group of points per held-out region, one point per model.
   The point is macro-F1 on that region; the whisker is its 95% bootstrap confidence
   interval (computed over the test records by src/loro.py). A small region gives a wide
   whisker, so look at the whiskers before saying one model beats another.

2. Basic-vs-full chart (needs the two files written by src.train, same dataset).
   One pair of bars per model: macro-F1 with the basic features next to the full features.
   Bars are the mean over the cross-validation folds; whiskers are +-1 standard deviation
   across folds. That is the spread between folds, not a confidence interval.

Output (<name> is taken from the input file names):
  results/plot_loro_<features name>.png
  results/plot_basic_vs_full_<name>.png
Charts made from a file whose name contains "dummy" are stamped DUMMY DATA.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save images without opening a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.config import MIN_REGION_RECORDS, RESULTS

# Same order as get_models(). Models that are not listed (added later) go at the end.
MODEL_ORDER = ["variant_rule", "majority", "logreg", "random_forest", "xgboost", "svm"]
MODEL_COLORS = {
    "variant_rule": "#7a7a7a", "majority": "#bdbdbd",          # baselines in grey
    "logreg": "#1f77b4", "random_forest": "#2ca02c", "xgboost": "#d62728", "svm": "#9467bd",
}

LORO_COLUMNS = ["held_out", "model", "n_test", "macro_f1", "f1_ci_low", "f1_ci_high"]
CV_COLUMNS = ["model", "fold", "macro_f1"]


def read_results(path, needed, made_by):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{path} not found. Make it first with: {made_by}")
    df = pd.read_csv(path)
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise ValueError(f"{path} has no column {missing}. Was it written by {made_by.split(' --')[0]}?")
    return df


def order_models(models):
    models = set(models)
    return [m for m in MODEL_ORDER if m in models] + sorted(models - set(MODEL_ORDER))


def colors_for(models):
    colors = dict(MODEL_COLORS)
    extra = [m for m in models if m not in colors]
    for i, m in enumerate(extra):
        colors[m] = plt.get_cmap("tab10")((6 + i) % 10)
    return colors


def stamp_if_dummy(fig, *paths):
    if any("dummy" in Path(p).stem.lower() for p in paths):
        fig.text(0.5, 0.5, "DUMMY DATA", ha="center", va="center", rotation=25,
                 fontsize=64, color="black", alpha=0.10)


def plot_loro(loro_csv):
    """Per-region macro-F1 with 95% CIs. Returns the saved path."""
    res = read_results(loro_csv, LORO_COLUMNS, "python -m src.loro --features data/processed/features_full_B.csv")
    models = order_models(res["model"].unique())
    colors = colors_for(models)
    regions = res.groupby("held_out")["n_test"].first().sort_values(ascending=False)  # biggest region first

    x = np.arange(len(regions))
    width = 0.8 / len(models)
    fig, ax = plt.subplots(figsize=(max(8.0, 1.8 * len(regions) + 4), 5.2))
    for i, model in enumerate(models):
        sub = res[res["model"] == model].set_index("held_out").reindex(regions.index)
        f1 = sub["macro_f1"].to_numpy(dtype=float)
        err = np.vstack([np.clip(f1 - sub["f1_ci_low"].to_numpy(dtype=float), 0, None),
                         np.clip(sub["f1_ci_high"].to_numpy(dtype=float) - f1, 0, None)])
        ax.errorbar(x + (i - (len(models) - 1) / 2) * width, f1, yerr=err, fmt="o", ms=5,
                    capsize=3, lw=1.4, color=colors[model], label=model)
    for edge in range(len(regions) - 1):
        ax.axvline(edge + 0.5, color="#dddddd", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r}\n(test n={n})" for r, n in regions.items()])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("macro-F1 on the held-out region")
    ax.set_title("Leave-one-region-out: macro-F1 per held-out region")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(title="model", frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.text(0.01, 0.012, "Point = macro-F1. Whisker = 95% bootstrap CI over the test records. "
             f"Regions with under {MIN_REGION_RECORDS} records or one severity class are not tested.",
             fontsize=8, color="#555555")
    stamp_if_dummy(fig, loro_csv)
    fig.tight_layout(rect=(0, 0.04, 1, 1))

    out = RESULTS / f"plot_{Path(loro_csv).stem}.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)

    table = res.pivot(index="held_out", columns="model", values="macro_f1")[models].loc[regions.index]
    print("Macro-F1 per held-out region:")
    print(table.round(3).to_string())
    return out


def summarise_cv(cv):
    g = cv.groupby("model")["macro_f1"]
    return pd.DataFrame({"mean": g.mean(), "std": g.std(), "folds": g.size()})


def plot_basic_vs_full(basic_csv, full_csv):
    """Basic vs full features, macro-F1 from cross-validation. Returns the saved path."""
    made_by = "python -m src.train --features data/processed/features_full_A.csv"
    basic = summarise_cv(read_results(basic_csv, CV_COLUMNS, made_by))
    full = summarise_cv(read_results(full_csv, CV_COLUMNS, made_by))
    shared = order_models(set(basic.index) & set(full.index))
    if not shared:
        raise ValueError("the two files have no model in common")
    left_out = sorted((set(basic.index) | set(full.index)) - set(shared))
    if left_out:
        print(f"note: left out (not in both files): {left_out}")
    if set(basic.loc[shared, "folds"]) != set(full.loc[shared, "folds"]):
        print("note: the two files used a different number of CV folds")
    basic, full = basic.loc[shared], full.loc[shared]

    x = np.arange(len(shared))
    width = 0.38
    fig, ax = plt.subplots(figsize=(max(7.0, 1.5 * len(shared) + 3), 5))
    for offset, data, label, color in [(-width / 2, basic, "basic features", "#b8c4d6"),
                                       (width / 2, full, "full features", "#2f4b7c")]:
        ax.bar(x + offset, data["mean"], width, color=color, edgecolor="white", label=label)
        ax.errorbar(x + offset, data["mean"], yerr=data["std"], fmt="none", ecolor="black", capsize=3, lw=1)
        for xi, mean, std in zip(x + offset, data["mean"], data["std"]):
            ax.text(xi, mean + std + 0.01, f"{mean:.2f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(shared)
    ax.set_ylim(0, min(1.05, max(float((full["mean"] + full["std"]).max()),
                                 float((basic["mean"] + basic["std"]).max())) + 0.1))
    ax.set_ylabel("macro-F1 (cross-validation)")
    ax.set_title("Basic vs full features")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    folds = int(full["folds"].max())
    fig.text(0.01, 0.012, f"Bar = mean over {folds} CV folds. Whisker = +-1 standard deviation across folds "
             "(spread between folds, not a confidence interval).", fontsize=8, color="#555555")
    stamp_if_dummy(fig, basic_csv, full_csv)
    fig.tight_layout(rect=(0, 0.04, 1, 1))

    name = Path(full_csv).stem.removeprefix("cv_features_full_")
    out = RESULTS / f"plot_basic_vs_full_{name}.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)

    table = pd.DataFrame({"basic_mean": basic["mean"], "basic_std": basic["std"],
                          "full_mean": full["mean"], "full_std": full["std"],
                          "change": full["mean"] - basic["mean"]})
    print("Macro-F1, basic vs full features:")
    print(table.round(3).to_string())
    return out


def main(loro, basic, full):
    saved = []
    if loro:
        saved.append(plot_loro(loro))
    if basic:
        saved.append(plot_basic_vs_full(basic, full))
    print()
    for path in saved:
        print(f"saved results/{path.name}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--loro", help="results/loro_<features>.csv, written by src.loro")
    ap.add_argument("--basic", help="results/cv_<features_basic...>.csv, written by src.train")
    ap.add_argument("--full", help="results/cv_<features_full...>.csv, written by src.train")
    args = ap.parse_args()
    if bool(args.basic) != bool(args.full):
        ap.error("--basic and --full must be given together")
    if not args.loro and not args.basic:
        ap.error("give --loro, or both --basic and --full (or all three)")
    try:
        main(args.loro, args.basic, args.full)
    except (FileNotFoundError, ValueError) as exc:
        raise SystemExit(f"error: {exc}")
