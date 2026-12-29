import numpy as np
import pandas as pd
from imblearn.over_sampling import SMOTE
from imblearn.pipeline import Pipeline as ImbPipeline
from sklearn.dummy import DummyClassifier
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from src.train import fit_model, get_smote_neighbors


def test_get_smote_neighbors_adapts_to_smallest_class():
    y = np.array([0, 0, 0, 0, 1, 1])
    assert get_smote_neighbors(y) == 1


def test_get_smote_neighbors_returns_none_for_single_sample_class():
    y = np.array([0, 0, 0, 1])
    assert get_smote_neighbors(y) is None


def test_get_smote_neighbors_uses_maximum_five():
    y = np.array([0] * 20 + [1] * 10)
    assert get_smote_neighbors(y) == 5


def test_fit_model_applies_smote_when_requested():
    X = pd.DataFrame({
        "feature": np.arange(30, dtype=float)
    })
    y = np.array([0] * 20 + [1] * 10)

    model = make_pipeline(
        SimpleImputer(strategy="median"),
        DummyClassifier(strategy="most_frequent"),
    )

    fitted = fit_model("test_model", model, X, y, smote=True)

    assert isinstance(fitted, ImbPipeline)
    assert isinstance(fitted.named_steps["smote"], SMOTE)
    assert fitted.named_steps["smote"].k_neighbors == 5


def test_fit_model_without_smote_keeps_original_pipeline():
    X = pd.DataFrame({"feature": np.arange(10, dtype=float)})
    y = np.array([0] * 7 + [1] * 3)

    model = make_pipeline(
        SimpleImputer(strategy="median"),
        DummyClassifier(strategy="most_frequent"),
    )

    fitted = fit_model("test_model", model, X, y)

    assert isinstance(fitted, type(model))
    assert "smote" not in fitted.named_steps


def test_variant_rule_and_majority_are_excluded_from_smote():
    X = pd.DataFrame({"feature": np.arange(10, dtype=float)})
    y = np.array([0] * 7 + [1] * 3)

    model = make_pipeline(
        SimpleImputer(strategy="median"),
        DummyClassifier(strategy="most_frequent"),
    )

    fitted = fit_model("majority", model, X, y, smote=True)

    assert "smote" not in fitted.named_steps


def test_fit_model_places_smote_after_scaling():
    X = pd.DataFrame({"feature": np.arange(30, dtype=float)})
    y = np.array([0] * 20 + [1] * 10)

    model = make_pipeline(
        SimpleImputer(strategy="median"),
        StandardScaler(),
        DummyClassifier(strategy="most_frequent"),
    )

    fitted = fit_model("test_model", model, X, y, smote=True)

    assert list(fitted.named_steps) == [
        "simpleimputer",
        "standardscaler",
        "smote",
        "dummyclassifier",
    ]