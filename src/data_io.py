"""Load a features file and split it into X, y, groups, regions."""
import pandas as pd
from sklearn.preprocessing import LabelEncoder

from src.config import SEVERITY_LEVELS
from src.features import META_COLS


def load_features(path, missense_only=False):
    df = pd.read_csv(path)
    df = df[df["severity"].isin(SEVERITY_LEVELS)].reset_index(drop=True)
    if missense_only:
        df = df[df["vtype_missense"] == 1].reset_index(drop=True)
    X = df.drop(columns=[c for c in META_COLS if c in df.columns])
    X = X.dropna(axis=1, how="all")  # drop features that are empty everywhere (e.g. before T4.3)
    encoder = LabelEncoder().fit(SEVERITY_LEVELS)
    y = encoder.transform(df["severity"])
    groups = df["hgvs_c"].fillna(df["record_id"])  # same variant never in train and test
    return df, X, y, groups, encoder