"""LightGBM, kept in its own file so src/models.py stays importable without it.

LightGBM is an optional dependency (`pip install lightgbm`). NI-6 wires this
into get_models() and adds it to requirements.txt; until then nothing imports
it, so a teammate who has not installed it can still run the whole pipeline.

    from src.lightgbm_model import make_lightgbm
    models["lightgbm"] = make_lightgbm()
"""
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline

from src.config import RANDOM_STATE


def make_lightgbm(n_estimators=300, learning_rate=0.05, num_leaves=15,
                  min_child_samples=20):
    """A LightGBM classifier wrapped like the models in src/models.py.

    The defaults are smaller than LightGBM's own on purpose. Dataset A is about
    4,800 rows and Dataset B about 1,000, where the stock num_leaves=31 and
    min_child_samples=20 let single leaves memorise a handful of variants.
    NI-4 can tune these properly; these are chosen to not overfit by default.

    class_weight="balanced" handles the roughly 4:1 severe imbalance, so this
    model does NOT belong in models.NEEDS_SAMPLE_WEIGHT (unlike XGBoost, which
    has no class_weight parameter).

    The SimpleImputer is here for comparability, not because LightGBM needs it
    -- LightGBM can split on NaN natively. Every model in the study gets the
    same preprocessing so the comparison measures the model rather than the
    missing-value strategy, and am_missing keeps the information either way.
    Worth revisiting if NI-4 has budget: am_score is NaN for 53% of Dataset A,
    and median-filling it is not obviously better than a dedicated NaN branch.
    """
    try:
        from lightgbm import LGBMClassifier
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError("lightgbm is not installed. Run: pip install lightgbm") from exc

    return make_pipeline(
        SimpleImputer(strategy="median"),
        LGBMClassifier(
            n_estimators=n_estimators,
            learning_rate=learning_rate,
            num_leaves=num_leaves,
            min_child_samples=min_child_samples,
            subsample=0.8,
            subsample_freq=1,       # without this, subsample is ignored
            colsample_bytree=0.8,
            class_weight="balanced",
            random_state=RANDOM_STATE,
            n_jobs=-1,
            verbose=-1,             # LightGBM is chatty about "no further splits"
        ),
    )