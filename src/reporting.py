"""Per-class and ordinal reports for trained models (tasks TV-6, MA-10).

Used by train.py. Predictions from all CV folds are pooled ("out-of-fold"), so every
record is counted exactly once, as a test case.

MA-10 adds three things to the per-class confusion matrices:

* **Ordinal metrics.** mild/moderate/severe is an ordered scale, and macro-F1 cannot see
  that order: calling a severe patient mild scores the same as calling them moderate.
  MAE on the scale and quadratic weighted kappa both charge more for being further wrong.
* **A severe-vs-rest score.** Severe is the class a clinician acts on, and it is the
  majority class here, so it can be read off a macro average only indirectly.
* **Suppression of per-class numbers computed on almost nothing.** A recall figure from
  three test records is noise printed to three decimal places.
"""
import matplotlib

matplotlib.use("Agg")  # save images without opening a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import (ConfusionMatrixDisplay, cohen_kappa_score,
                             confusion_matrix, f1_score, recall_score)

from src.config import RESULTS, SEVERITY_LEVELS

# Below this many pooled test records, a per-class figure is not reported.
MIN_CLASS_SUPPORT = 5


def _ranks(class_names):
    """Position of each encoded class on the mild < moderate < severe scale.

    The encoder happens to number the classes alphabetically, which for these three
    names is also severity order. That is a coincidence, not a guarantee, so the rank
    is looked up by name instead of trusting the integer.
    """
    missing = [c for c in class_names if c not in SEVERITY_LEVELS]
    if missing:
        raise ValueError(f"not on the severity scale: {missing}")
    return np.array([SEVERITY_LEVELS.index(c) for c in class_names])


def ordinal_scores(y_true, y_pred, class_names):
    """Metrics that respect the order of the severity scale, for one model."""
    rank = _ranks(class_names)
    true_rank, pred_rank = rank[y_true], rank[y_pred]

    severe = SEVERITY_LEVELS.index("severe")
    true_severe = (true_rank == severe).astype(int)
    pred_severe = (pred_rank == severe).astype(int)

    return {
        # average number of steps wrong on the three-point scale
        "ordinal_mae": float(np.mean(np.abs(true_rank - pred_rank))),
        # 1.0 is perfect, 0.0 is chance; errors are charged by the square of the gap
        "quadratic_kappa": float(cohen_kappa_score(true_rank, pred_rank,
                                                   weights="quadratic")),
        "severe_vs_rest_f1": float(f1_score(true_severe, pred_severe, zero_division=0)),
        "n": int(len(y_true)),
    }


def save_ordinal_report(oof, class_names, tag):
    """Write results/ordinal_<tag>.csv: one row per model."""
    table = pd.DataFrame(
        [{"model": name, **ordinal_scores(y_true, y_pred, class_names)}
         for name, (y_true, y_pred) in oof.items()]
    ).set_index("model").round(3)
    table = table.sort_values("quadratic_kappa", ascending=False)
    table.to_csv(RESULTS / f"ordinal_{tag}.csv")
    print("\nOrdinal metrics (pooled over folds):")
    print(table)
    print(f"saved results/ordinal_{tag}.csv")
    return table


def save_class_reports(oof, class_names, tag):
    """oof: {model_name: (y_true array, y_pred array)} pooled over all folds."""
    labels = list(range(len(class_names)))
    recall_rows = []
    fig, axes = plt.subplots(1, len(oof), figsize=(4 * len(oof), 4), squeeze=False)

    thin = []
    for ax, (name, (y_true, y_pred)) in zip(axes[0], oof.items()):
        cm = confusion_matrix(y_true, y_pred, labels=labels)
        pd.DataFrame(cm, index=[f"true_{c}" for c in class_names],
                     columns=[f"pred_{c}" for c in class_names]).to_csv(
            RESULTS / f"confusion_{tag}_{name}.csv")

        ConfusionMatrixDisplay(cm, display_labels=class_names).plot(
            ax=ax, cmap="Greys", colorbar=False)
        ax.set_title(name)

        recall = recall_score(y_true, y_pred, labels=labels, average=None, zero_division=0)
        support = np.bincount(y_true, minlength=len(class_names))
        # A recall computed on a handful of records is noise; report it as missing
        # rather than as a number someone might quote.
        row = {}
        for cls, value, n in zip(class_names, recall, support):
            row[cls] = round(float(value), 3) if n >= MIN_CLASS_SUPPORT else np.nan
            if n < MIN_CLASS_SUPPORT:
                thin.append((name, cls, int(n)))
        recall_rows.append({"model": name, **row})

    fig.tight_layout()
    fig.savefig(RESULTS / f"confusion_{tag}.png", dpi=150)
    plt.close(fig)

    recall_df = pd.DataFrame(recall_rows).set_index("model")
    recall_df.to_csv(RESULTS / f"per_class_recall_{tag}.csv")
    print("\nPer-class recall (pooled over folds):")
    print(recall_df)
    if thin:
        seen = sorted({(c, n) for _, c, n in thin})
        print(f"  blank = fewer than {MIN_CLASS_SUPPORT} pooled test records: "
              + ", ".join(f"{c} (n={n})" for c, n in seen))
    print(f"saved results/confusion_{tag}.png, confusion_{tag}_<model>.csv, "
          f"per_class_recall_{tag}.csv")

    save_ordinal_report(oof, class_names, tag)
