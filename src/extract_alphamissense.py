"""Keep only the F8 and F9 rows of the AlphaMissense amino-acid file (task TV-2).

1. Download AlphaMissense_aa_substitutions.tsv.gz (1.2 GB) from https://zenodo.org/records/10813168
2. Put it in data/raw/alphamissense/
3. python -m src.extract_alphamissense

Takes a few minutes: the file has ~216 million rows, read in chunks.
Output: data/reference/alphamissense_f8_f9.csv (small, safe to commit)
"""
import pandas as pd

from src.config import DATA_RAW, DATA_REF, PROTEIN_LENGTH, UNIPROT_ID

SOURCE = DATA_RAW / "alphamissense" / "AlphaMissense_aa_substitutions.tsv"
COLUMNS = ["uniprot_id", "protein_variant", "am_pathogenicity", "am_class"]


def main():
    if not SOURCE.exists():
        raise SystemExit(f"Download the file first: {SOURCE}")
    wanted = set(UNIPROT_ID.values())
    parts = []
    # Copyright lines start with '#'. The column header (if present) is read as a normal
    # row and then dropped by the uniprot_id filter, so either file layout works.
    reader = pd.read_csv(SOURCE, sep="\t", comment="#", names=COLUMNS, dtype=str,
                         chunksize=2_000_000)
    for i, chunk in enumerate(reader, 1):
        parts.append(chunk[chunk["uniprot_id"].isin(wanted)])
        if i % 10 == 0:
            print(f"  read {i * 2} million rows...")

    out = pd.concat(parts, ignore_index=True)
    out["am_pathogenicity"] = out["am_pathogenicity"].astype(float)
    DATA_REF.mkdir(parents=True, exist_ok=True)
    out.to_csv(DATA_REF / "alphamissense_f8_f9.csv", index=False)

    # Sanity check: every position should have 19 possible substitutions.
    gene_of = {v: k for k, v in UNIPROT_ID.items()}
    for uid, group in out.groupby("uniprot_id"):
        gene = gene_of[uid]
        positions = group["protein_variant"].str[1:-1].astype(int)
        print(f"{gene} ({uid}): {len(group)} variants, positions {positions.min()}-{positions.max()} "
              f"(expected 1-{PROTEIN_LENGTH[gene]}, about {19 * PROTEIN_LENGTH[gene]} variants)")
    print(f"saved {DATA_REF / 'alphamissense_f8_f9.csv'}")


if __name__ == "__main__":
    main()