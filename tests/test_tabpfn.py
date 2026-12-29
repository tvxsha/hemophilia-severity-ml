import pytest
from sklearn.base import BaseEstimator, clone

from src.tabpfn_model import make_tabpfn


def test_make_tabpfn_returns_sklearn_compatible_classifier():
    pytest.importorskip("tabpfn")

    model = make_tabpfn()

    assert isinstance(model, BaseEstimator)
    assert callable(model.fit)
    assert callable(model.predict)

    cloned = clone(model)
    assert isinstance(cloned, BaseEstimator)
