"""Optional TabPFN classifier factory."""


def make_tabpfn(**kwargs):
    """Return a scikit-learn-compatible TabPFN classifier.

    TabPFN is an optional dependency. It is imported only when this
    factory is called, so the rest of the project works without it.
    """
    try:
        from tabpfn import TabPFNClassifier
    except ImportError as exc:
        raise ImportError(
            "TabPFN is optional. Install it with: pip install tabpfn"
        ) from exc

    return TabPFNClassifier(**kwargs)
