"""TV-11: the LightGBM wrapper. Skipped entirely when lightgbm is not installed.

    pip install lightgbm
    pytest tests/test_lightgbm.py -v
"""
import numpy as np
import pytest
from sklearn.metrics import f1_score

from src.config import RANDOM_STATE

pytest.importorskip("lightgbm", reason="pip install lightgbm to run these tests")

from src.lightgbm_model import make_lightgbm  # noqa: E402  (after importorskip)

CLASSES = ["mild", "moderate", "severe"]


def make_data(n=600, seed=0):
    """Data shaped like ours: 3 imbalanced classes, one real signal, some NaN.

    The proportions mirror Dataset A (about 64% severe, 20% mild, 16%
    moderate) and one column is all-NaN, the way am_score is for every
    non-missense row.
    """
    rng = np.random.default_rng(seed)
    y = np.array(rng.choice(CLASSES, size=n, p=[0.20, 0.16, 0.64]))
    signal = np.array([CLASSES.index(label) for label in y], dtype=float)
    X = np.column_stack([
        signal + rng.normal(0, 0.25, n),   # separates the classes
        rng.normal(0, 1, n),               # noise
        rng.normal(0, 1, n),               # noise
        np.full(n, np.nan),                # a column with nothing in it
    ])
    # scatter missing values through the signal column, like am_score
    X[rng.random(n) < 0.3, 0] = np.nan
    return X, y


def test_pipeline_is_configured_as_intended():
    model = make_lightgbm()
    clf = model.steps[-1][1]
    assert clf.class_weight == "balanced", "the severe class is ~4x the others"
    assert clf.random_state == RANDOM_STATE
    assert clf.num_leaves < 31, "LightGBM's default overfits a dataset this size"


def test_fits_and_predicts_all_three_classes():
    X, y = make_data()
    model = make_lightgbm().fit(X, y)
    pred = model.predict(X)
    assert len(pred) == len(y)
    assert set(pred) <= set(CLASSES)


def test_survives_a_column_that_is_entirely_missing():
    """am_score is all-NaN until TV-2 has been run, so this must not crash."""
    X, y = make_data()
    assert np.isnan(X[:, 3]).all()
    make_lightgbm().fit(X, y).predict(X)


def test_same_seed_gives_the_same_predictions():
    X, y = make_data()
    first = make_lightgbm().fit(X, y).predict(X)
    second = make_lightgbm().fit(X, y).predict(X)
    assert np.array_equal(first, second)


def test_beats_always_guessing_severe():
    """Guard against a wrapper that fits but has learned nothing.

    This checks the wiring, not the science. Macro-F1 is used because always
    guessing "severe" scores 0.64 on accuracy but only 0.26 on macro-F1 --
    which is the whole reason macro-F1 is the project's primary metric.

    The 0.70 floor is not arbitrary: 30% of rows have their signal column set
    to NaN, so those rows carry no information at all and the best achievable
    score here is around 0.8. A broken wrapper would land near 0.26.
    """
    X_train, y_train = make_data(seed=0)
    X_test, y_test = make_data(seed=1)

    model = make_lightgbm().fit(X_train, y_train)
    learned = f1_score(y_test, model.predict(X_test), average="macro")
    majority = f1_score(y_test, np.full(len(y_test), "severe"), average="macro")

    assert learned > majority, f"macro-F1 {learned:.2f} vs {majority:.2f} for always-severe"
    assert learned > 0.70, f"macro-F1 {learned:.2f} on a mostly separable problem"