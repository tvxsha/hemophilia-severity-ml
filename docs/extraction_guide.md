# How to extract a paper

1. Copy `templates/paper_extraction_template.csv` to `data/raw/papers/<FirstAuthorYear>.csv` and delete the example row.
2. One row per **patient**. If the paper says "variant X in 4 patients", add 4 rows.
3. `record_id`: `<FirstAuthorYear>-001`, `-002`, …
4. `gene`: `F8` or `F9`.
5. `hgvs_c`, `hgvs_p`: copy exactly as printed. If the paper uses old (mature-protein) numbering, say so in the PR; Maria converts it in MA-6.
6. `variant_type`: leave blank, except `inversion` (with `inv22` or `inv1` in `hgvs_c`) or `large_deletion`.
7. `factor_level_pct`: FVIII/FIX activity in % if given (`<1` is fine).
8. `severity`: as written in the paper (used only when there is no factor level).
9. `country`: the patients' country. Leave `region` blank. If the country is new, ask Peehu to add it to `region_map.csv`.
10. `source`: same as the file name. `reference`: the DOI.
11. Check each distinct `hgvs_c` on https://variantvalidator.org (transcript `NM_000132.3` for F8, `NM_000133.4` for F9). Fix typos.
12. Run `python -m src.clean_papers` and fix everything listed for your file in `data/processed/dataset_B_problems.csv`.
13. Ask a teammate to spot-check 10 rows against the paper before merging.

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