"""Shared paths and constants. Import from here instead of hard-coding values."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_RAW = ROOT / "data" / "raw"
DATA_PAPERS = DATA_RAW / "papers"
DATA_REF = ROOT / "data" / "reference"
DATA_PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"

RANDOM_STATE = 42

SEVERITY_LEVELS = ["mild", "moderate", "severe"]

REGIONS = [
    "Europe", "North America", "Latin America", "West Asia",
    "South Asia", "East Asia", "Southeast Asia", "Africa", "Oceania",
]

VARIANT_TYPES = [
    "missense", "nonsense", "frameshift", "splice", "inframe_indel",
    "synonymous", "inversion", "large_deletion", "other",
]

# Columns every record in the master table must have (see templates/).
MASTER_COLUMNS = [
    "record_id", "gene", "hgvs_c", "hgvs_p", "variant_type",
    "factor_level_pct", "severity", "country", "region", "source", "reference",
]

# Full precursor protein length (HGVS p. numbering starts at Met1).
PROTEIN_LENGTH = {"F8": 2351, "F9": 461}
UNIPROT_ID = {"F8": "P00451", "F9": "P00740"}

# A region is used as a leave-one-region-out test fold only if it has
# at least this many records and at least two severity classes.
MIN_REGION_RECORDS = 30