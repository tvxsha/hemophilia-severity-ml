"""TabPFN pipeline tests. Skipped when TabPFN is not installed."""

import numpy as np
import pytest
from sklearn.base import clone
from sklearn.metrics import f1_score
from sklearn.pipeline import Pipeline

from src.config import RANDOM_STATE

pytest.importorskip("tabpfn", reason="pip install tabpfn to run these tests")

from src.tabpfn_model import make_tabpfn  # noqa: E402


CLASSES = ["mild", "moderate", "severe"]


def make_data(n=300, seed=0):
    """Synthetic three-class data with missing values."""
    rng = np.random.default_rng(seed)
    y = np.array(rng.choice(CLASSES, size=n, p=[0.20, 0.16, 0.64]))

    signal = np.array([CLASSES.index(label) for label in y], dtype=float)

    X = np.column_stack([
        signal + rng.normal(0, 0.2, n),
        rng.normal(0, 1, n),
        rng.normal(0, 1, n),
        np.full(n, np.nan),
    ])

    X[rng.random(n) < 0.3, 0] = np.nan
    return X, y


def test_make_tabpfn_returns_pipeline():
    model = make_tabpfn()

    assert isinstance(model, Pipeline)
    assert model.steps[-1][0] == "tabpfnclassifier"
    assert model.steps[0][0] == "simpleimputer"

    cloned = clone(model)
    assert isinstance(cloned, Pipeline)


def test_pipeline_fits_and_predicts_all_three_classes():
    X_train, y_train = make_data(seed=0)
    X_test, y_test = make_data(seed=1)

    model = make_tabpfn()
    model.fit(X_train, y_train)
    predictions = model.predict(X_test)

    assert len(predictions) == len(y_test)
    assert set(predictions) <= set(CLASSES)


def test_pipeline_beats_always_guessing_severe():
    """Check that TabPFN learns a useful signal on synthetic data."""
    X_train, y_train = make_data(seed=0)
    X_test, y_test = make_data(seed=1)

    model = make_tabpfn()
    model.fit(X_train, y_train)
    predictions = model.predict(X_test)

    learned = f1_score(y_test, predictions, average="macro")
    majority = f1_score(
        y_test,
        np.full(len(y_test), "severe"),
        average="macro",
    )

    assert learned > majority, (
        f"TabPFN macro-F1 {learned:.2f} did not beat "
        f"always-severe baseline {majority:.2f}"
    )
    assert learned > 0.45, f"Macro-F1 too low: {learned:.2f}"


def test_pipeline_uses_project_random_state():
    model = make_tabpfn()
    classifier = model.steps[-1][1]

    assert classifier.random_state == RANDOM_STATE
