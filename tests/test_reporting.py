"""Tests for the ordinal metrics and per-class suppression added in MA-10."""
import numpy as np
import pandas as pd
import pytest

from src.config import RESULTS
from src.reporting import (MIN_CLASS_SUPPORT, ordinal_scores, save_class_reports,
                           save_ordinal_report)

NAMES = ["mild", "moderate", "severe"]  # the order LabelEncoder produces


def test_perfect_prediction_scores_perfectly():
    y = np.array([0, 1, 2, 2, 1, 0])
    s = ordinal_scores(y, y, NAMES)
    assert s["ordinal_mae"] == 0.0
    assert s["quadratic_kappa"] == 1.0
    assert s["severe_vs_rest_f1"] == 1.0
    assert s["n"] == 6


def test_being_further_wrong_costs_more():
    true = np.array([2, 2, 2, 2])
    one_step = ordinal_scores(true, np.array([1, 1, 1, 1]), NAMES)
    two_steps = ordinal_scores(true, np.array([0, 0, 0, 0]), NAMES)
    assert two_steps["ordinal_mae"] > one_step["ordinal_mae"]
    # this is the whole point of MA-10: macro-F1 cannot tell these two apart
    assert one_step["ordinal_mae"] == 1.0
    assert two_steps["ordinal_mae"] == 2.0


def test_rank_comes_from_the_name_not_the_integer():
    """A different encoder ordering must not silently invert the scale."""
    names = ["severe", "mild", "moderate"]  # severe=0, mild=1, moderate=2
    y = np.array([0, 1, 2])
    assert ordinal_scores(y, y, names)["ordinal_mae"] == 0.0
    # predicting mild (1) for a severe (0) patient is two steps on the scale
    s = ordinal_scores(np.array([0]), np.array([1]), names)
    assert s["ordinal_mae"] == 2.0


def test_class_not_on_the_scale_is_rejected():
    with pytest.raises(ValueError, match="severity scale"):
        ordinal_scores(np.array([0, 1]), np.array([0, 1]), ["mild", "fatal"])


def test_severe_vs_rest_ignores_the_mild_moderate_split():
    true = np.array([0, 1, 2, 2])
    # every non-severe patient misclassified, but only as each other
    pred = np.array([1, 0, 2, 2])
    assert ordinal_scores(true, pred, NAMES)["severe_vs_rest_f1"] == 1.0


def test_thin_classes_are_suppressed(tmp_path):
    # 40 severe, 40 mild, 3 moderate: moderate is below the threshold
    y_true = np.array([0] * 40 + [1] * 3 + [2] * 40)
    y_pred = y_true.copy()
    save_class_reports({"toy": (y_true, y_pred)}, NAMES, "pytest_thin")

    recall = pd.read_csv(RESULTS / "per_class_recall_pytest_thin.csv").set_index("model")
    assert pd.isna(recall.loc["toy", "moderate"])   # n=3, below the threshold
    assert recall.loc["toy", "mild"] == 1.0         # n=40, reported
    assert recall.loc["toy", "severe"] == 1.0
    assert MIN_CLASS_SUPPORT == 5


def test_ordinal_report_is_written_and_sorted():
    y = np.array([0, 1, 2, 2, 1, 0])
    oof = {"good": (y, y), "bad": (y, np.full_like(y, 2))}
    table = save_ordinal_report(oof, NAMES, "pytest_order")
    assert list(table.index) == ["good", "bad"]     # best kappa first
    assert (RESULTS / "ordinal_pytest_order.csv").exists()