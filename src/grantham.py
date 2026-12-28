"""Grantham (1974) distance between amino acids.

Grantham, R. (1974). Amino acid difference formula to help explain protein
evolution. Science, 185(4154), 862-864. doi:10.1126/science.185.4154.862

The values below are Table 2 of that paper, which scores each pair on
composition, polarity and molecular volume. They run from 5 (Leu/Ile) to
215 (Cys/Trp): a higher score means a more radical substitution.

The published table is used verbatim rather than recomputed from the
formula in Table 1, because the formula does not reproduce Grantham's own
rounding and several pairs come out one lower.
"""
import math

ORDER = "SRLPTAVGIFYCHQNKDEMW"

# Table 2, Grantham (1974). Rows and columns both follow ORDER.
_ROWS = [
    "  0 110 145  74  58  99 124  56 142 155 144 112  89  68  46 121  65  80 135 177",
    "110   0 102 103  71 112  96 125  97  97  77 180  29  43  86  26  96  54  91 101",
    "145 102   0  98  92  96  32 138   5  22  36 198  99 113 153 107 172 138  15  61",
    " 74 103  98   0  38  27  68  42  95 114 110 169  77  76  91 103 108  93  87 147",
    " 58  71  92  38   0  58  69  59  89 103  92 149  47  42  65  78  85  65  81 128",
    " 99 112  96  27  58   0  64  60  94 113 112 195  86  91 111 106 126 107  84 148",
    "124  96  32  68  69  64   0 109  29  50  55 192  84  96 133  97 152 121  21  88",
    " 56 125 138  42  59  60 109   0 135 153 147 159  98  87  80 127  94  98 127 184",
    "142  97   5  95  89  94  29 135   0  21  33 198  94 109 149 102 168 134  10  61",
    "155  97  22 114 103 113  50 153  21   0  22 205 100 116 158 102 177 140  28  40",
    "144  77  36 110  92 112  55 147  33  22   0 194  83  99 143  85 160 122  36  37",
    "112 180 198 169 149 195 192 159 198 205 194   0 174 154 139 202 154 170 196 215",
    " 89  29  99  77  47  86  84  98  94 100  83 174   0  24  68  32  81  40  87 115",
    " 68  43 113  76  42  91  96  87 109 116  99 154  24   0  46  53  61  29 101 130",
    " 46  86 153  91  65 111 133  80 149 158 143 139  68  46   0  94  23  42 142 174",
    "121  26 107 103  78 106  97 127 102 102  85 202  32  53  94   0 101  56  95 110",
    " 65  96 172 108  85 126 152  94 168 177 160 154  81  61  23 101   0  45 160 181",
    " 80  54 138  93  65 107 121  98 134 140 122 170  40  29  42  56  45   0 126 152",
    "135  91  15  87  81  84  21 127  10  28  36 196  87 101 142  95 160 126   0  67",
    "177 101  61 147 128 148  88 184  61  40  37 215 115 130 174 110 181 152  67   0",
]

DISTANCES = {
    (a, b): int(v)
    for a, row in zip(ORDER, _ROWS)
    for b, v in zip(ORDER, row.split())
}


def grantham_distance(ref, alt):
    """Distance between two one-letter amino acids.

    Returns nan when either residue is missing or is not one of the 20
    standard amino acids, which covers stop codons ("*") and the rows whose
    protein change could not be parsed.
    """
    if ref is None or alt is None:
        return math.nan
    try:
        return float(DISTANCES[(ref, alt)])
    except (KeyError, TypeError):
        return math.nan