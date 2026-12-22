"""Real variants from published papers, used to pin down the HGVS parser.

Every case below was copied from a paper the team has screened, in the exact
notation the paper printed. Papers do not agree on how to write a protein
change: some use one-letter codes (p.V30I), some three-letter (p.Val30Ile),
some wrap it in brackets (p.(Val30Ile)), and stop codons appear as *, Ter or
the word "stop". The parser has to cope with all of them, because the team
copies what the paper prints.

    pytest tests/test_parser_cases.py -v
"""
import pytest

from src.utils import infer_variant_type, parse_protein_change

# (hgvs_c, hgvs_p, expected variant_type, where it came from)
VARIANT_TYPE_CASES = [
    # --- Radic 2012, Argentina, F9 (Thromb Haemost 109:24) -------------------
    # This paper prints protein changes in one-letter code.
    ("c.88G>A", "p.V30I", "missense", "Radic 2012 case 1"),
    ("c.316G>A", "p.G106S", "missense", "Radic 2012 case 6"),
    ("c.223C>T", "p.R75*", "nonsense", "Radic 2012 case 34"),
    ("c.103G>T", "p.E35*", "nonsense", "Radic 2012 case 33"),
    ("c.252+2T>G", None, "splice", "Radic 2012 case 42, donor site"),
    ("c.253-2A>G", None, "splice", "Radic 2012 case 44, acceptor site"),
    ("c.88+1_4delGTTT", None, "splice", "Radic 2012 case 47, donor site deletion"),
    ("c.-35G>A", None, "other", "Radic 2012 case 46, HB Leiden promoter"),
    ("c.76_77delGinsAGATATCCTAAA", "p.A26Rfs*14", "frameshift", "Radic 2012 case 48"),
    ("c.862_863delGA", "p.E288Tfs*22", "frameshift", "Radic 2012 case 49"),

    # --- Bach 2025, Vietnam, F9 (J Blood Med 16:163) -------------------------
    # Three-letter codes wrapped in brackets.
    ("c.127C>T", "p.(Arg43Trp)", "missense", "Bach 2025 variant 5"),
    ("c.223C>T", "p.(Arg75*)", "nonsense", "Bach 2025 variant 15"),
    ("c.161_162del", "p.(Glu54Valfs*7)", "frameshift", "Bach 2025 variant 9"),
    ("c.277+4A>G", None, "splice", "Bach 2025 variant 18, intron 3"),
    ("c.278-3A>G", None, "splice", "Bach 2025 variant 19, intron 3"),
    ("c.518_520del", "p.(Ala173del)", "inframe_indel", "Bach 2025 variant 32"),
    ("c.-21C>T", None, "other", "Bach 2025 variant 2, promoter, HB Leyden"),
    ("c.1372dup", "p.(Thr458Asnfs*18)", "frameshift", "Bach 2025 variant 81"),
    ("c.929delA", "p.(Asn210Ilefs15*)", "frameshift", "Bach 2025 variant 52, odd fs order"),
    ("c.418-?_864+?del", "p.(?)", "large_deletion", "Bach 2025 variant 26, exons 4-6"),
    ("c.115-?_2782+?del", "p.(?)", "large_deletion", "Bach 2025 variant 83, whole gene"),

    # --- Jiang 2025, Guangxi China, F8 (Turk J Hematol 42:299) ---------------
    ("c.6371A>G", "p.(Tyr2124Cys)", "missense", "Jiang 2025 patient 1"),
    ("c.1573G>T", "p.(Gly525*)", "nonsense", "Jiang 2025 patient 14"),
    ("c.3605delA", "p.(His1202Leufs*16)", "frameshift", "Jiang 2025 patient 16"),
    ("c.4380delA", "p.(Asn1460Ifs*5)", "frameshift", "Jiang 2025 patient 18, one-letter in fs"),
    ("c.5219+2_5219+12del", None, "splice", "Jiang 2025 patient 21"),
    ("c.5954G>C", "p.(Arg1985P)", "missense", "Jiang 2025 patient 2, mixed 3-letter + 1-letter"),

    # --- Munkhuu 2024, Mongolia, F9 (Mol Genet Genomic Med 12:e2495) ---------
    ("c.344 A>G", "p.Tyr115Cys", "missense", "Munkhuu 2024 HB-018, stray space in c."),
    ("c.223C>T", "p.Arg75stop", "nonsense", "Munkhuu 2024 HB-060, 'stop' spelling"),
    ("c.187_188del", "p.Glu63Metfs*7", "frameshift", "Munkhuu 2024 HB-080"),
    ("c.1314_1314delA", "p.Gly439Alafs*44", "frameshift", "Munkhuu 2024 HB-110"),
    ("c.464G>C", "p.Cys155Ser", "missense", "Munkhuu 2024 HB-057"),

    # --- F8 inversions -------------------------------------------------------
    # No HGVS exists for these; the team writes the short name in hgvs_c.
    ("inv22", None, "inversion", "Jiang 2025 patients 54-74"),
    ("Inv1", None, "inversion", "Jiang 2025 patients 75-78"),

    # --- Extraction template -------------------------------------------------
    ("c.6046C>T", "p.Arg2016Trp", "missense", "templates/paper_extraction_template.csv"),

    # --- Format checks, not taken from one paper -----------------------------
    ("c.1636C>T", "p.Arg546Ter", "nonsense", "format check: Ter spelling"),
    ("c.1272C>T", "p.Leu424Leu", "synonymous", "format check: same ref and alt"),
]

# (hgvs_p, expected (ref, position, alt) in one-letter code)
PROTEIN_CASES = [
    ("p.Val30Ile", ("V", 30, "I")),
    ("p.V30I", ("V", 30, "I")),
    ("p.(Arg43Trp)", ("R", 43, "W")),
    ("p.(Tyr2124Cys)", ("Y", 2124, "C")),
    ("p.R75*", ("R", 75, "*")),
    ("p.(Arg75*)", ("R", 75, "*")),
    ("p.Arg75stop", ("R", 75, "*")),
    ("p.Arg546Ter", ("R", 546, "*")),
    ("p.Glu35Ter", ("E", 35, "*")),
    ("p.(Gly525*)", ("G", 525, "*")),
    ("p.(Arg1985P)", ("R", 1985, "P")),
    # Not substitutions: the parser should say so rather than guess.
    (None, (None, None, None)),
    ("p.(?)", (None, None, None)),
    ("p.Ala26Argfs*14", (None, None, None)),
    ("p.Val92_Asp131del", (None, None, None)),
]


@pytest.mark.parametrize("hgvs_c,hgvs_p,expected,source", VARIANT_TYPE_CASES)
def test_variant_type(hgvs_c, hgvs_p, expected, source):
    got = infer_variant_type(hgvs_c, hgvs_p)
    assert got == expected, f"{source}: {hgvs_c} / {hgvs_p} gave {got!r}, wanted {expected!r}"


@pytest.mark.parametrize("hgvs_p,expected", PROTEIN_CASES)
def test_protein_change(hgvs_p, expected):
    assert parse_protein_change(hgvs_p) == expected


def test_large_deletion_must_be_set_by_hand():
    """A known limitation, kept here so nobody rediscovers it the hard way.

    Radic 2012 case 51 is a deletion of the whole of exon 6, but the paper
    writes its protein change as p.Ala173_Gly242delfs*5. From the strings
    alone that is indistinguishable from a small frameshift, so the parser
    calls it a frameshift. Whoever extracts the paper has to write
    variant_type=large_deletion in the CSV; clean_papers.py keeps whatever
    the extractor wrote and only falls back to the parser when the column
    is blank or not a recognised type.
    """
    assert infer_variant_type(None, "p.Ala173_Gly242delfs*5") == "frameshift"