"""Per-class reports for trained models: confusion matrices and per-class recall (task TV-6).

Used by train.py. Predictions from all CV folds are pooled ("out-of-fold"), so every
record is counted exactly once, as a test case.
"""
import matplotlib

matplotlib.use("Agg")  # save images without opening a window
import matplotlib.pyplot as plt
import pandas as pd
from sklearn.metrics import ConfusionMatrixDisplay, confusion_matrix, recall_score

from src.config import RESULTS


def save_class_reports(oof, class_names, tag):
    """oof: {model_name: (y_true array, y_pred array)} pooled over all folds."""
    labels = list(range(len(class_names)))
    recall_rows = []
    fig, axes = plt.subplots(1, len(oof), figsize=(4 * len(oof), 4), squeeze=False)

    for ax, (name, (y_true, y_pred)) in zip(axes[0], oof.items()):
        cm = confusion_matrix(y_true, y_pred, labels=labels)
        pd.DataFrame(cm, index=[f"true_{c}" for c in class_names],
                     columns=[f"pred_{c}" for c in class_names]).to_csv(
            RESULTS / f"confusion_{tag}_{name}.csv")

        ConfusionMatrixDisplay(cm, display_labels=class_names).plot(
            ax=ax, cmap="Greys", colorbar=False)
        ax.set_title(name)

        recall = recall_score(y_true, y_pred, labels=labels, average=None, zero_division=0)
        recall_rows.append({"model": name, **{c: round(r, 3) for c, r in zip(class_names, recall)}})

    fig.tight_layout()
    fig.savefig(RESULTS / f"confusion_{tag}.png", dpi=150)
    plt.close(fig)

    recall_df = pd.DataFrame(recall_rows).set_index("model")
    recall_df.to_csv(RESULTS / f"per_class_recall_{tag}.csv")
    print("\nPer-class recall (pooled over folds):")
    print(recall_df)
    print(f"saved results/confusion_{tag}.png, confusion_{tag}_<model>.csv, per_class_recall_{tag}.csv")