# How to extract a paper

1. Copy `templates/paper_extraction_template.csv` to `data/raw/papers/<FirstAuthorYear>.csv` and delete the example row.
2. One row per **patient**. If the paper says "variant X in 4 patients", add 4 rows.
3. `record_id`: `<FirstAuthorYear>-001`, `-002`, …
4. `gene`: `F8` or `F9`.
5. `hgvs_c`, `hgvs_p`: must be in HGVS form — read **Variant notation** below before you start. Do not copy legacy numbering through unconverted; convert it while you still have the paper open.
6. `variant_type`: leave blank and let the parser work it out from the HGVS, except `inversion` (put `inv22` or `inv1` in `hgvs_c`) and `large_deletion`, which it cannot tell from the text alone. Filling it in correctly does no harm, but a wrong value overrides the parser.
7. `factor_level_pct`: FVIII/FIX activity in % if given (`<1` is fine).
8. `severity`: as written in the paper (used only when there is no factor level).
9. `country`: the patients' country. Leave `region` blank. If the country is new, ask Peehu to add it to `region_map.csv`.
10. `source`: same as the file name. `reference`: the DOI.
11. Check each distinct `hgvs_c` on https://variantvalidator.org (transcript `NM_000132.3` for F8, `NM_000133.4` for F9). If it does not validate, your notation is wrong — fix it before opening the PR. This is the step that catches legacy numbering, so do not skip it.
12. Run `python -m src.clean_papers` and fix everything listed for your file in `data/processed/dataset_B_problems.csv`.
13. Ask a teammate to spot-check 10 rows against the paper before merging.

## Variant notation

This is where a first extraction usually goes wrong, so it is worth two minutes.

Everything downstream keys on these two columns: the parser reads the amino acid
change out of `hgvs_p`, the AlphaMissense score is looked up from it, dedup matches
on `hgvs_c`, and cross-validation groups folds by `hgvs_c` so the same variant never
appears in training and test at once. A row in the wrong notation does not fail
loudly — it silently loses its features and can never be matched against the same
variant from another cohort.

| Column | Required form | Right | Wrong |
|---|---|---|---|
| `hgvs_c` | starts with `c.`, plain `>` | `c.653A>C` | `30105A→C`, `653A>C`, `g.30105A>C` |
| `hgvs_p` | starts with `p.`, three- or one-letter | `p.Thr264Pro`, `p.T264P` | `Thr264Pro`, `218Thr>Pro` |

Three traps:

**Use `>`, not `→`.** Copying from a PDF usually brings the arrow character across.
Nothing in the pipeline reads it. The same goes for any other non-ASCII character
that comes along for the ride.

**Protein positions are precursor numbering, not mature-protein numbering.** Older
papers often number from the start of the mature protein, after the signal peptide
has been cut off. We use the precursor, because that is what UniProt and
AlphaMissense use. A negative position such as `Arg-4Trp` is proof you are looking
at mature numbering — the precursor has no residue before 1.

- F9: mature + 46 = precursor (28-residue signal peptide + 18-residue propeptide)
- F8: mature + 19 = precursor (19-residue signal peptide)

**Bare numbers in the thousands are genomic, not cDNA.** `30105`, `6428`, `17689`
with no `c.` in front are positions in a legacy genomic scheme.

### Converting legacy numbering

The CDC files from NI-1 are a conversion table. Open `CHAMP.xlsx` or `CHBMP.xlsx`
from the Drive folder and go to the Variant List sheet:

- **CHBMP (F9)**: `Yoshitake Nucleotide No.` sits beside `HGVS cDNA Name`, and
  `Mature Protein Change` beside `HGVS Protein Name`.
- **CHAMP (F8)**: `hg19 Coordinates` sits beside `HGVS cDNA`, and `Mature Protein`
  beside `HGVS Protein`.

Find your number in the legacy column and copy the HGVS values off the same row.
That is authoritative, and it fixes the cDNA position and the protein change in one
step.

If a variant is not in the CDC list, put it through https://variantvalidator.org
(`NM_000132.3` for F8, `NM_000133.4` for F9). If it still will not resolve, ask in
the group chat rather than guessing.

### Patients with no variant found

Some papers include patients in whom no causative variant was identified. Leave
those out of the CSV and say in the PR how many you dropped and why — an empty
`hgvs_c` gets flagged by `clean_papers` and otherwise looks like a mistake.

### Worked example

`data/raw/papers/Radic2012.csv` is the shape to copy: 55 patients, one row each,
HGVS throughout, `large_deletion` set by hand where the notation could not express
it.

## Extra cohorts

Filled in by Tvisha (TV-3). Anyone who finishes early can take one: write your name in "Taken by".

| Cohort | Country | Region | Gene | Patients | Table location | Open access link | Status |
|---|---|---|---|---|---|---|---|
| Radic et al. 2012 (Thromb Haemost 109:24) | Argentina | Latin America | F9 | 55 | Table 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4220540 | qualifies — TV-4 first |
| Zahari et al. 2018 (Mediterr J Hematol Infect Dis 10:e2018056) | Malaysia | Southeast Asia | F8+F9 | 115 (~57 tabled) | Table 2 (F8), Table 4 (F9) | https://pmc.ncbi.nlm.nih.gov/articles/PMC6131101 | qualifies (no factor level) |
| Bach et al. 2025 (J Blood Med 16:163) | Vietnam | Southeast Asia | F9 | 143 | Table 2 (one row per variant, n per row) | https://doi.org/10.2147/JBM.S514338 | expandable |
| Owaidah et al. 2023 (Clin Appl Thromb Hemost 29) | Saudi Arabia | West Asia | F8+F9 | 135 (~30 tabled) | Table 3 (per variant), Table 4 (2 pts); Suppl. Tables 1–2 | https://doi.org/10.1177/10760296231182410 | expandable (fetch supplement; drop F9 c.580A>G) |
| Zhang et al. 2023 (Glob Med Genet 10:247) | China (Shanxi) | East Asia | F8 | 52 | Table 1 (inversions), Table 2 (sequenced) | https://pmc.ncbi.nlm.nih.gov/articles/PMC10499503/ | qualifies |
| Khanum 2014 MD thesis (Cardiff) | Pakistan | South Asia | F8 | 92 | Thesis Table 4.1 | https://orca.cardiff.ac.uk/id/eprint/59450/1/2014KhanumFMD.pdf | qualifies (derive severity; check numbering) |
| Nair et al. 2014 (PLoS ONE) | India (Mumbai) | South Asia | F8 | 62 | Table 1 | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4028251/ | qualifies (no inversion patients) |
| Nasirnejad Sola et al. 2020 (Clin Case Rep 8:2976) | Iran | West Asia | F8 | 30 | Table 1 + Table 2 joined on S-ID | https://pmc.ncbi.nlm.nih.gov/articles/PMC7752620/ | qualifies (FVIII in ranges) |
| Parrado Jara et al. 2020 (Mol Genet Genomic Med 8:e1210) | Colombia | Latin America | F9 | 20 | Table 1 + Table 2 joined on HB-ID | https://pmc.ncbi.nlm.nih.gov/articles/PMC7216803 | qualifies (small) |
| Sarmiento Doncel et al. 2024 (Life 14:1041) | Colombia | Latin America | F8 | 21 | Table 1 | https://doi.org/10.3390/life14081041 | qualifies (all severe) |
| Obaida & Al-Musawi 2026 (J Fac Med Baghdad 68:19) | Iraq | West Asia | F9 | 40 (~12–19 usable) | Table 5 + Discussion text | https://doi.org/10.32007/jfacmedbaghdad3218 | expandable (partial severity) |
| Elmahmoudi et al. 2012 (Diagn Pathol 7:93) | Tunisia | Africa | F8 | 28 (22 families) | Table 2 + Table 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC3487796 | partial (one row per family) |
| El-Kamah et al. 2021 (J Genet Eng Biotechnol 19:75) | Egypt | Africa | F9 | 11 | Table 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC8128942 | qualifies (small) |
| Mosaad et al. 2020 (Mol Genet Genomic Med 9:e1575) | Egypt | Africa | F8 | 60 (~12 rows) | Table 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC8077131 | partial (all severe, grouped row) |
| Bester 2023 MMedSc dissertation (UFS) | South Africa | Africa | F9 | 21 | Table 4.14 (+4.11, 4.12) | https://scholar.ufs.ac.za/items/6db912e8-15a1-4c26-8c01-752c66d6ba77/full | qualifies (small, almost all severe) |
| Khan et al. 2017 (Clin Appl Thromb Hemost 24:741) | Pakistan | South Asia | F9 | 34 | Table 2 (FIX:C values comma-separated per variant) | https://pmc.ncbi.nlm.nih.gov/articles/PMC6714882 | reconstructable |
| Jiang et al. 2025 (Turk J Hematol 42:299) | China (Guangxi) | East Asia | F8 | 78 (~70 usable) | Tables 1–4 | https://pdf.journalagent.com/tjh/pdfs/TJH_42_4_299_305.pdf | partial (patient counts inconsistent) |
| Liu et al. 2023 CAHEA (Thromb Haemost 123:1151) | China (Hunan/Guangdong/Shandong) | East Asia | F8 | 131 pedigrees | Table 1 | https://doi.org/10.1055/a-2107-0702 | expandable — overlaps PE-2, remove duplicates |
| Munkhuu et al. 2024 (Mol Genet Genomic Med 12:e2495) | Mongolia | East Asia | F9 | 8 (6 usable) | Tables 1–2 | https://doi.org/10.1002/mgg3.2495 | qualifies (tiny) |
| Wang et al. 2024 (Front Pediatr 12:1366990) | China (central/western) | East Asia | F9 | 185 | Supplement? (not checked) | https://www.frontiersin.org/journals/pediatrics/articles/10.3389/fped.2024.1366990/full | lead — check supplement |
| Zidani et al. 2018 (Biodiversitas 19:52) | Algeria | Africa | F9 | 39 | Unknown | https://smujo.id/biodiv/article/view/2325 | lead — open PDF |