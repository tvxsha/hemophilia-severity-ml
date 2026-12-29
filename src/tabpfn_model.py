"""Optional TabPFN classifier factory.

TabPFN is kept separate from src/models.py because it is an optional,
resource-intensive dependency.
"""

from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline

from src.config import RANDOM_STATE


def make_tabpfn(**kwargs):
    """Return a reproducible TabPFN classification pipeline.

    TabPFN v2 is designed for datasets with up to approximately 10,000
    samples, 500 features and 10 classes. Dataset A (about 4,808 samples,
    60 features and 3 classes) is within these limits.

    Older TabPFN v1 releases have a much smaller sample limit (around
    1,000), so use v2 for this project.

    Median imputation is important because am_score is missing for
    approximately 53% of Dataset A. The imputer also makes this pipeline
    compatible with the preprocessing conventions used by other models.

    TabPFN remains optional and is imported only when this factory is called.
    """
    try:
        from tabpfn import TabPFNClassifier
    except ImportError as exc:
        raise ImportError(
            "TabPFN is optional. Install it with: pip install tabpfn"
        ) from exc

    kwargs.setdefault("random_state", RANDOM_STATE)

    return make_pipeline(
        SimpleImputer(strategy="median"),
        TabPFNClassifier(**kwargs),
    )
