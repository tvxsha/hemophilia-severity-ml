# Roadmap

Hemophilia severity ML · Team: Niveditha, Rakshita, Tvisha, Maria, Peehu · Guide: Dr. Nivitha K

## Rules

- When a task is done, put an `x` in its box: `- [ ]` → `- [x]`. Tick only your own section.
- One branch per task, named after its ID: `ni-3`, `ma-4`, … Open a PR into `main`; one teammate reviews it.
- **Only edit the files listed on your task.** No two people share a file, so merge conflicts should not happen.
- **Do not edit `ROADMAP.md` in a task PR.** Ticks go on `main` after the PR is merged — that is the only reason this file has caused conflicts.
- Need a change in someone else's file? Ask them in the group chat instead of editing it yourself.
- **Now** tasks can start today. **Later** tasks wait for the item in *(needs …)*; by then your code is already written and tested on dummy data.
- Before pushing: `pytest` passes and `python -m src.train --features data/processed/features_full_dummy.csv` runs.
- How to extract a paper: [docs/extraction_guide.md](docs/extraction_guide.md)

## Everyone

- [ ] **ALL-0** · Clone repo, set up `.venv`, run `pytest` and the dummy pipeline from the README · 1h
- [ ] **ALL-1** · Write your report section (Sprint 3) · 3–5h
- [ ] **ALL-2** · Final slides and viva practice · 2h

## Niveditha · Dataset A and models

Now
- [x] **NI-1** · Download CDC CHAMP + CHBMP, fill `COLUMN_MAP`, build `dataset_A.csv`, upload it to Drive · `src/clean_cdc.py` · 9h
- [x] **NI-2** · Extract Atik et al. 2020 (Turkey, 270 HA; 42 extracted — Table 1 is novel variants only) · `data/raw/papers/Atik2020.csv` · 6h
- [x] **NI-3** · Add the variant-type rule baseline (null variants → severe) · `src/models.py` · 3h
- [x] **NI-4** · Hyperparameter tuning with nested grouped CV, as its own script `python -m src.tune` · `src/tune.py` (new) · 5h
- [x] **NI-7** · Use CDC's own `Variant Type` column for Dataset A instead of inferring; match case-insensitively, split inversions out via `Mechanism` · `src/clean_cdc.py` · 3h
- [x] **NI-8** · Extract El-Kamah et al. 2021 (Egypt, F9, 11 patients, all three severities) · `data/raw/papers/ElKamah2021.csv` · 2h
- [x] **NI-9** · Extract Abdi et al. 2014 (Algeria, F8, 7 patients with per-patient FVIII:C%) · `data/raw/papers/Abdi2014.csv` · 3h
- [ ] **NI-6** · Add TabPFN and LightGBM to `get_models()` and to `requirements.txt`; check both run on dummy data and that the skipped tests now execute · `src/models.py`, `requirements.txt` · 2h

Later
- [ ] **NI-5** · Final runs on real Dataset A (basic vs full, all vs missense-only) → `results/summary_A.md` · *(needs TV-9)* · 4h

## Rakshita · Dataset B and data quality

Now
- [x] **RA-1** · Check if EAHAD records patient country and allows export; email the curator if not (do not scrape) · `docs/decisions.md` · 3h
- [x] **RA-3** · Add dedup (same gene + hgvs_c + country) to Dataset B, with a test — report-only, never drops rows · `src/clean_papers.py`, `tests/test_dedup.py` (new) · 3h
- [x] **RA-4** · Add a `--smote` flag (SMOTE on training folds only) · `src/train.py` · 3h
- [x] **RA-5** · Extract Zahari et al. 2018 (Malaysia, F8 + F9; 50 extracted, 47 inversion patients reported as counts only) · `data/raw/papers/Zahari2018.csv` · 6h
- [x] **RA-8** · Write a TabPFN wrapper `make_tabpfn()` that returns a scikit-learn-compatible classifier, with a test that is skipped if `tabpfn` is not installed · `src/tabpfn_model.py` (new), `tests/test_tabpfn.py` (new) · 5h
- [x] **RA-9** · Extend validation: check that `hgvs_c` and `hgvs_p` describe the same change (codon = ceil(c_pos / 3), and the ref>alt base at that codon position can produce ref_aa → alt_aa), and that `variant_type` is in `config.VARIANT_TYPES` instead of being silently replaced · `src/validation.py`, `src/clean_papers.py`, `tests/test_validation.py` · 3h

Later
- [ ] **RA-6** · Build `dataset_B.csv` from all paper CSVs, send problems back to extractors, upload to Drive · *(needs all paper CSVs)* · 5h
- [ ] **RA-7** · Choose leave-one-region-out test regions (≥ 30 records, ≥ 2 classes) · `docs/decisions.md` · *(needs RA-6)* · 2h
- [ ] **RA-10** · Leave-one-source-out inside South Asia (Kulkarni / Nair / NorthIndiaHB) and compare the drop against leave-one-region-out, to measure how much "regional" variation is really between-cohort variation · `src/loro.py`, `docs/decisions.md` · *(needs RA-6)* · 4h

## Tvisha · Repo, features and AlphaMissense

Now
- [x] **TV-1** · Create repo, add collaborators, create team Drive folder · 2h
- [x] **TV-2** · Download AlphaMissense, run `extract_alphamissense` · `data/reference/alphamissense_f8_f9.csv` · 2h
- [x] **TV-3** · Find 3+ non-European cohorts with per-patient tables · `docs/extraction_guide.md` (Extra cohorts table) · 4h
- [x] **TV-4** · Extract one cohort from TV-3 · `data/raw/papers/<Author><Year>.csv` · 4h
- [x] **TV-5** · 30+ real variants as parser tests; fix the parser where they fail · `tests/test_parser_cases.py` (new), `src/utils.py` · 4h
- [x] **TV-6** · Confusion matrices and per-class recall · `src/reporting.py`, `src/train.py` · 2h
- [x] **TV-11** · Write a LightGBM wrapper `make_lightgbm()` with balanced class weights, with a test that is skipped if `lightgbm` is not installed · `src/lightgbm_model.py` (new), `tests/test_lightgbm.py` (new) · 3h
- [x] **TV-7** · Review PRs (ongoing) · 2h
- [x] **TV-12** · Decide how to handle compound severity labels (Moderate/Severe etc.) and fix `normalise_severity` · `src/utils.py`, `docs/decisions.md` · 2h
- [x] **TV-13** · Flag bad variant notation in `clean_papers` (legacy numbering, missing `c.`/`p.` prefix, non-ASCII) · `src/validation.py` (new), `src/clean_papers.py`, `tests/test_validation.py` (new) · 2h

Later
- [x] **TV-8** · Check AlphaMissense matches ≥ 90% of missense rows in Dataset A · *(needs NI-1)* · 3h
- [ ] **TV-9** · Build real `features_basic_*` and `features_full_*` for A and B, upload to Drive · *(needs RA-6)* · 3h
- [ ] **TV-10** · One command that rebuilds everything from raw data, including `src/plots.py` and `src/explain.py` · `src/run_all.py` (new) · *(needs TV-9)* · 3h

## Maria · Biology features

Now
- [x] **MA-2** · Extract Kulkarni et al. 2021 (Karnataka, HB; 90 extracted, 60 had no identified mutation) · `data/raw/papers/Kulkarni2021.csv` · 6h
- [x] **MA-3** · Fill FVIII and FIX domain boundaries from UniProt P00451 / P00740 · `src/features.py` (`DOMAINS`) · 3h
- [x] **MA-4** · Grantham distance feature, with a test · `src/grantham.py` (new), `src/features.py`, `tests/test_grantham.py` (new) · 3h
- [x] **MA-5** · Per-residue conservation for FVIII and FIX; write the method in decisions · `data/reference/conservation_f8_f9.csv` · 7h
- [x] **MA-6** · Check 100 random Dataset A variants with VariantValidator; convert flagged old numbering · *(needs NI-1)* · 4h
- [x] **MA-8** · Extract Nair et al. 2014 (Mumbai, HA; 61 extracted, per-patient FVIII:C% and severity) · `data/raw/papers/Nair2014.csv` · 4h

Later
- [ ] **MA-9** · Genotype–phenotype discordance: quantify it by variant type, audit the three non-severe `inv22` rows in Li 2023, and test how many patients change class when the ISTH cutoffs move ±0.5% · `docs/decisions.md`, `notebooks/03_discordance.ipynb` (new) · *(needs RA-6)* · 4h
- [ ] **MA-10** · Add ordinal metrics (MAE on the mild/moderate/severe scale, quadratic weighted kappa) and a severe-vs-rest score alongside macro-F1; suppress per-class metrics where the class has fewer than 5 test records · `src/reporting.py` · *(needs TV-9)* · 3h

## Peehu · Analysis and evaluation

Now
- [x] **PE-1** · Extract North Indian hemophilia B families (Haematologica, 18 families) · `data/raw/papers/NorthIndiaHB.csv` · 4h
- [x] **PE-2** · Extract Li et al. 2023 (Guangzhou, 193 HA + HB) · `data/raw/papers/Li2023.csv` · 6h
- [x] **PE-3** · Keep the country → region map up to date (others ask you to add countries) · `data/reference/region_map.csv` · 1h
- [x] **PE-4** · EDA notebooks on dummy data: class counts per gene and region, variant-type mix · `notebooks/01_eda_A.ipynb`, `02_eda_B.ipynb` (new) · 5h
- [x] **PE-5** · SHAP summary plot for Random Forest and XGBoost · `src/explain.py` (new) · 3h
- [x] **PE-6** · Per-region macro-F1 chart with CIs + basic-vs-full chart · `src/plots.py` (new) · 3h
- [ ] **PE-9** · Extract Elhawary et al. 2012 (Tunisia, F8, 28 patients) — check the table is per-patient before starting · `data/raw/papers/Elhawary2012.csv` · 4h
- [ ] **PE-10** · Extract Mosaad et al. 2021 (Egypt, F8) — Table 1 groups P12–P20 on one row, so expect ~11 usable records and do not invent rows for the grouped ones · `data/raw/papers/Mosaad2021.csv` · 3h

Later
- [ ] **PE-7** · Run the EDA notebooks on real data; one-line takeaway under each plot · *(needs RA-6)* · 3h
- [ ] **PE-8** · Run leave-one-region-out on real Dataset B; regenerate plots and SHAP · *(needs TV-9, RA-7)* · 4h

## Dropped

Recorded so nobody re-opens them.

- **MA-1** · Ray et al. 2024 (North India, 60 severe HA). Paywalled, not in VIT's Wiley subscription. Also no longer needed: with Kulkarni, Nair and NorthIndiaHB, South Asia is 166 records across three cohorts and the best-balanced region we have, and 60 more all-severe rows would push it from 51% to 64% severe.
- **RA-2** · CDC US hemophilia B cohort (229 patients). CHBMP is variant-level with patient counts, not patient rows — the counts do not resolve (227 vs 229, patients carrying multiple mutations, no patient IDs). The only per-patient table is 15 inhibitor patients, which is both under the 30-record threshold and ascertainment-biased. CHBMP is already in the project as Dataset A via NI-1, and MLOF is not an alternative because its variants are deposited into CHBMP. Dataset B therefore has no North America region.

## Africa

Africa is defined in `region_map.csv` and currently holds 18 records (NI-8, NI-9). It needs PE-9 and PE-10 to clear the 30-record threshold and become a leave-one-region-out region.

## Hand-offs

| File | Made by | Needed by |
| --- | --- | --- |
| `dataset_A.csv` | NI-1 | TV-8, TV-9, MA-6, PE-7 |
| paper CSVs | everyone | RA-6 |
| `dataset_B.csv` | RA-6 | TV-9, PE-7, PE-8, RA-10, MA-9 |
| domains, Grantham, conservation | MA-3, MA-4, MA-5 | TV-9 |
| `features_*.csv` | TV-9 | NI-5, PE-8, MA-10 |
| `src/tabpfn_model.py` | RA-8 | NI-6 |
| `src/lightgbm_model.py` | TV-11 | NI-6 |

Generated CSVs are not in git: share them in the Drive `processed/` folder and post in the group chat.

## Report split (ALL-1)

| Member | Sections |
| --- | --- |
| Niveditha | Dataset A, models, pooled results |
| Rakshita | Dataset B curation, regional results |
| Tvisha | System architecture, feature engineering |
| Maria | Biology background, does the model match known biology |
| Peehu | Introduction, literature review, evaluation method, conclusion |
