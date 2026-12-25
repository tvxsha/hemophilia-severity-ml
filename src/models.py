"""The models we compare. Every model gets the same preprocessing and class weighting."""
import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from xgboost import XGBClassifier

from src.config import RANDOM_STATE, SEVERITY_LEVELS

# Variants that destroy the protein outright ("null" variants).
NULL_TYPES = ("nonsense", "frameshift", "large_deletion", "inversion")


class VariantTypeRule(BaseEstimator, ClassifierMixin):
    """Rule baseline: null variants are severe; everything else gets the class that
    is most common among the non-null variants in the training data.

    It reads only the one-hot `vtype_*` columns, so it needs a DataFrame (no imputer
    or scaler in front of it). Any ML model that cannot beat this is not learning
    anything beyond "is the protein destroyed?".
    """

    def __init__(self, null_types=NULL_TYPES):
        self.null_types = null_types

    def _is_null(self, X):
        cols = [f"vtype_{t}" for t in self.null_types]
        return X[cols].sum(axis=1).to_numpy() > 0

    def fit(self, X, y):
        y = np.asarray(y)
        self.classes_ = np.unique(y)
        # Labels are integers from LabelEncoder, which sorts "mild" < "moderate" < "severe".
        self.severe_ = sorted(SEVERITY_LEVELS).index("severe")
        rest = y[~self._is_null(X)]
        pool = rest if len(rest) else y
        values, counts = np.unique(pool, return_counts=True)
        self.fallback_ = values[counts.argmax()]
        return self

    def predict(self, X):
        return np.where(self._is_null(X), self.severe_, self.fallback_)


def get_models():
    """name -> unfitted model. Add or tune models here (tasks T5.1, T5.2)."""
    return {
        "variant_rule": VariantTypeRule(),
        "majority": make_pipeline(
            SimpleImputer(strategy="median"),
            DummyClassifier(strategy="most_frequent")),
        "logreg": make_pipeline(
            SimpleImputer(strategy="median"), StandardScaler(),
            LogisticRegression(class_weight="balanced", max_iter=2000, C=1.0)),
        "random_forest": make_pipeline(
            SimpleImputer(strategy="median"),
            RandomForestClassifier(n_estimators=400, class_weight="balanced",
                                   random_state=RANDOM_STATE, n_jobs=-1)),
        "xgboost": make_pipeline(
            SimpleImputer(strategy="median"),
            XGBClassifier(n_estimators=300, max_depth=5, learning_rate=0.1,
                          eval_metric="mlogloss", random_state=RANDOM_STATE)),
        "svm": make_pipeline(
            SimpleImputer(strategy="median"), StandardScaler(),
            SVC(kernel="rbf", C=1.0, gamma="scale", class_weight="balanced")),
    }


# XGBoost has no class_weight, so it gets per-sample weights at fit time.
NEEDS_SAMPLE_WEIGHT = {"xgboost"}