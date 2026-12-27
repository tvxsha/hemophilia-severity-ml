"""PE-5 follow-up: tests for src/explain.py. Skipped when shap is not installed.

    pip install shap
    pytest tests/test_explain.py -v

The end-to-end test builds fake data with the real feature builder, so if a change to
the feature columns (TV-9) breaks explain.py, this is where it shows up. It uses XGBoost
only and a tiny SHAP sample so it stays fast, and writes everything to a temporary
folder, so it never touches data/ or results/.
"""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip("shap", reason="pip install shap to run these tests")

from src import explain, features, make_dummy_data  # noqa: E402  (after importorskip)
from src.features import META_COLS  # noqa: E402


def test_shared_feature_order_uses_all_classes():
    # values: (rows, features, classes). Feature 2 is large for class 1 only, feature 0 for
    # class 0 only, feature 1 matters a little for both, feature 3 not at all.
    values = np.zeros((4, 4, 2))
    values[:, 0, 0] = 2.0
    values[:, 2, 1] = 3.0
    values[:, 1, :] = 0.5
    assert list(explain.shared_feature_order(values, top=3)) == [2, 0, 1]
    assert list(explain.shared_feature_order(values, top=10)) == [2, 0, 1, 3]  # top larger than the feature count


def test_explain_end_to_end(tmp_path, monkeypatch):
    # send every file the pipeline writes into the temporary folder
    monkeypatch.setattr(make_dummy_data, "DATA_PROCESSED", tmp_path)
    monkeypatch.setattr(features, "DATA_PROCESSED", tmp_path)
    monkeypatch.setattr(explain, "RESULTS", tmp_path)

    make_dummy_data.main(n=300)
    features.main(tmp_path / "dummy_master.csv", "t")
    features_file = tmp_path / "features_full_t.csv"
    explain.main(str(features_file), missense_only=False, models=["xgboost"], top=5, max_rows=20)

    tag = "features_full_t"
    for name in (f"shap_{tag}_bar.png", f"shap_{tag}_xgboost_beeswarm.png", f"shap_importance_{tag}.csv"):
        assert (tmp_path / name).stat().st_size > 0, f"{name} was not written"

    table = pd.read_csv(tmp_path / f"shap_importance_{tag}.csv")
    assert set(table["model"]) == {"xgboost"}
    assert set(table["severity"]) == {"mild", "moderate", "severe"}
    assert (table["mean_abs_shap"] >= 0).all()
    assert table["mean_abs_shap"].sum() > 0

    # every feature in the output is a real column of the features file (names did not get lost)
    columns = set(pd.read_csv(features_file, nrows=1).columns) - set(META_COLS)
    assert set(table["feature"]) <= columns
