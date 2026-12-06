"""Keep only the F8 and F9 rows of the AlphaMissense amino-acid file.

1. Download AlphaMissense_aa_substitutions.tsv.gz from https://zenodo.org/records/10813168
2. Put it in data/raw/alphamissense/
3. python -m src.extract_alphamissense

Output: data/reference/alphamissense_f8_f9.csv (small, safe to commit)
"""
import pandas as pd

from src.config import DATA_RAW, DATA_REF, UNIPROT_ID

SOURCE = DATA_RAW / "alphamissense" / "AlphaMissense_aa_substitutions.tsv.gz"


def main():
    if not SOURCE.exists():
        raise SystemExit(f"Download the file first: {SOURCE}")
    wanted = set(UNIPROT_ID.values())
    parts = []
    # The file starts with comment lines beginning with '#'
    for chunk in pd.read_csv(SOURCE, sep="\t", comment="#", chunksize=1_000_000,
                             names=["uniprot_id", "protein_variant", "am_pathogenicity", "am_class"]):
        parts.append(chunk[chunk["uniprot_id"].isin(wanted)])
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(DATA_REF / "alphamissense_f8_f9.csv", index=False)
    print(out.groupby("uniprot_id").size())


if __name__ == "__main__":
    main()