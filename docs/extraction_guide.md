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

| Paper | Country | Patients | Link | Taken by |
| --- | --- | --- | --- | --- |
| | | | | |