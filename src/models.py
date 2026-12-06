"""The models we compare. Every model gets the same preprocessing and class weighting."""
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from xgboost import XGBClassifier

from src.config import RANDOM_STATE


def get_models():
    """name -> unfitted model. Add or tune models here (tasks T5.1, T5.2)."""
    return {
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