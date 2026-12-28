"""Build per-residue conservation scores for FVIII and FIX (MA-5).

    python -m src.build_conservation

Writes data/reference/conservation_f8_f9.csv with columns gene,position,conservation.

Method
------
For each gene we take the reviewed (Swiss-Prot) ortholog from a fixed set of
vertebrate species, align each ortholog to the human sequence with a global
pairwise alignment, and score each human residue position by how conserved
that column is across the orthologs.

Conservation is 1 - H / ln(20), where H is the Shannon entropy of the amino
acids seen at that position (gaps excluded). It runs from 0 (every ortholog
differs) to 1 (every ortholog has the same residue as human). Positions where
fewer than MIN_SEQS orthologs align are left blank rather than guessed.

The number of sequences sets the floor of that scale: where n sequences
align at a position, the lowest reachable score there is 1 - ln(n)/ln(20).
n is per position, not per gene - a gap in one ortholog drops that column
to a smaller n - so the floor moves from row to row, and n_seqs records it
for each position. Positions built from different n are not strictly
comparable, which is why the ortholog set is kept as wide as possible:
Swiss-Prot alone gives F8 only four species, so unreviewed (TrEMBL)
entries are accepted as a fallback, filtered on length to keep out
fragments and mispredictions. n_seqs is a diagnostic in the CSV only -
features.py reads gene, position and conservation, so it does not reach
the model.

Pairwise-to-reference alignment is used instead of a full multiple alignment
so the script needs no external aligner, and because we only ever need scores
indexed by human precursor position, which is what HGVS p. and the DOMAINS
table in features.py use.
"""
import math
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter

from Bio import Align

UNIPROT = "https://rest.uniprot.org/uniprotkb"

# Reviewed orthologs are fetched by gene symbol + taxon so no accession is
# hard-coded. Species chosen to span mammals, bird, amphibian and fish, which
# is wide enough that a conserved column means something.
SPECIES = {
    9606: "human",
    9598: "chimpanzee",
    10090: "mouse",
    10116: "rat",
    9615: "dog",
    9913: "cattle",
    9823: "pig",
    9986: "rabbit",
    9031: "chicken",
    8364: "frog",
    7955: "zebrafish",
}
HUMAN = 9606
GENES = ("F8", "F9")
MIN_SEQS = 4
AA = "ACDEFGHIKLMNPQRSTVWY"
# A candidate is rejected if its length differs from human by more than this.
# TrEMBL holds fragments and gene predictions; a real ortholog of F8 or F9 is
# close to human in length.
LENGTH_TOLERANCE = 0.2


def _entries(query, size):
    url = f"{UNIPROT}/search?query={urllib.parse.quote(query)}&format=fasta&size={size}"
    with urllib.request.urlopen(url, timeout=60) as r:
        text = r.read().decode().strip()
    if not text:
        return []
    out = []
    for block in text.split("\n>"):
        header, *seq_lines = block.lstrip(">").split("\n")
        out.append((header, "".join(seq_lines).upper()))
    return out


def fetch_ortholog(gene, taxon, human_len=None):
    """Best ortholog for one species: Swiss-Prot first, then TrEMBL.

    Returns (header, sequence, reviewed) or (None, None, None).
    """
    base = f"gene_exact:{gene} AND organism_id:{taxon}"

    for entry in _entries(f"{base} AND reviewed:true", 1):
        return entry[0], entry[1], True

    if human_len is None:
        return None, None, None
    for header, seq in _entries(f"{base} AND reviewed:false", 10):
        if "(Fragment)" in header:
            continue
        if abs(len(seq) - human_len) / human_len <= LENGTH_TOLERANCE:
            return header, seq, False
    return None, None, None


def aligner():
    a = Align.PairwiseAligner(scoring="blastp")
    a.mode = "global"
    a.open_internal_gap_score = -11
    a.extend_internal_gap_score = -1
    a.end_gap_score = 0.0  # ragged N/C termini between species are not penalised
    return a


def column_residues(human_seq, other_seq, al):
    """Residue of `other_seq` opposite each human position (1-based)."""
    alignment = al.align(human_seq, other_seq)[0]
    out = {}
    for (h_start, h_end), (o_start, o_end) in zip(*alignment.aligned):
        for k in range(h_end - h_start):
            out[h_start + k + 1] = other_seq[o_start + k]
    return out


def conservation(residues):
    """Normalised Shannon entropy, 1 = fully conserved."""
    counts = Counter(r for r in residues if r in AA)
    n = sum(counts.values())
    if n == 0:
        return None
    h = -sum((c / n) * math.log(c / n) for c in counts.values())
    return round(1 - h / math.log(20), 4)


def main():
    rows = []
    for gene in GENES:
        header, human_seq, _ = fetch_ortholog(gene, HUMAN)
        if human_seq is None:
            sys.exit(f"no reviewed human sequence for {gene}")
        print(f"{gene}: human {len(human_seq)} aa  ({header.split('|')[1]})")

        al = aligner()
        per_position = {i: [human_seq[i - 1]] for i in range(1, len(human_seq) + 1)}
        used = ["human"]
        for taxon, name in SPECIES.items():
            if taxon == HUMAN:
                continue
            time.sleep(0.5)
            hdr, seq, reviewed = fetch_ortholog(gene, taxon, len(human_seq))
            if seq is None:
                print(f"  {name}: no usable entry, skipped")
                continue
            for pos, res in column_residues(human_seq, seq, al).items():
                per_position[pos].append(res)
            used.append(name)
            source = "Swiss-Prot" if reviewed else "TrEMBL"
            print(f"  {name}: {len(seq)} aa  [{source} {hdr.split('|')[1]}]")
        floor = round(1 - math.log(len(used)) / math.log(20), 3)
        print(f"  aligned {len(used)} sequences: {', '.join(used)}")
        print(f"  lowest reachable score with {len(used)} sequences: {floor}")

        for pos in range(1, len(human_seq) + 1):
            residues = per_position[pos]
            n = len([r for r in residues if r in AA])
            score = conservation(residues) if len(residues) >= MIN_SEQS else None
            rows.append((gene, pos, "" if score is None else score, n))

    out = "data/reference/conservation_f8_f9.csv"
    with open(out, "w", newline="") as f:
        f.write("gene,position,conservation,n_seqs\n")
        for gene, pos, score, n in rows:
            f.write(f"{gene},{pos},{score},{n}\n")
    scored = sum(1 for _, _, s, _ in rows if s != "")
    print(f"\nwrote {out}: {len(rows)} positions, {scored} scored")


if __name__ == "__main__":
    main()