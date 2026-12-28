# Roadmap

Hemophilia severity ML · Team: Niveditha, Rakshita, Tvisha, Maria, Peehu · Guide: Dr. Nivitha K

## Rules

- When a task is done, put an `x` in its box: `- [ ]` → `- [x]`. Tick only your own section.
- One branch per task, named after its ID: `ni-3`, `ma-4`, … Open a PR into `main`; one teammate reviews it.
- **Only edit the files listed on your task.** No two people share a file, so merge conflicts should not happen.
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
- [ ] **NI-2** · Extract Atik et al. 2020 (Turkey, 270 HA) · `data/raw/papers/Atik2020.csv` · 6h
- [x] **NI-3** · Add the variant-type rule baseline (null variants → severe) · `src/models.py` · 3h
- [x] **NI-4** · Hyperparameter tuning with nested grouped CV, as its own script `python -m src.tune` · `src/tune.py` (new) · 5h
- [x] **NI-7** · Use CDC's own `Variant Type` column for Dataset A instead of inferring; match case-insensitively, split inversions out via `Mechanism` · `src/clean_cdc.py` · 3h

Later
- [ ] **NI-5** · Final runs on real Dataset A (basic vs full, all vs missense-only) → `results/summary_A.md` · *(needs TV-9)* · 4h
- [ ] **NI-6** · Add TabPFN and LightGBM to `get_models()` and to `requirements.txt`; check both run on dummy data · `src/models.py`, `requirements.txt` · *(needs RA-8, TV-11)* · 2h

## Rakshita · Dataset B and data quality

Now
- [x] **RA-1** · Check if EAHAD records patient country and allows export; email the curator if not (do not scrape) · `docs/decisions.md` · 3h
- [ ] **RA-2** · Extract CDC US hemophilia B cohort (229 patients) · `data/raw/papers/CDC_HB_US.csv` · 5h
- [ ] **RA-3** · Add dedup (same gene + hgvs_c + country) to Dataset B, with a test · `src/clean_papers.py`, `tests/test_dedup.py` (new) · 3h
- [ ] **RA-4** · Add a `--smote` flag (SMOTE on training folds only) · `src/train.py` · 3h
- [ ] **RA-5** · Extract Zahari et al. 2018 (Malaysia, F8 + F9, ~57 patients) — EAHAD holds no patient country, so Southeast Asia comes from a published cohort instead · `data/raw/papers/Zahari2018.csv` · 6h
- [ ] **RA-8** · Write a TabPFN wrapper `make_tabpfn()` that returns a scikit-learn-compatible classifier, with a test that is skipped if `tabpfn` is not installed · `src/tabpfn_model.py` (new), `tests/test_tabpfn.py` (new) · 5h

Later
- [ ] **RA-6** · Build `dataset_B.csv` from all paper CSVs, send problems back to extractors, upload to Drive · *(needs all paper CSVs)* · 5h
- [ ] **RA-7** · Choose leave-one-region-out test regions (≥ 30 records, ≥ 2 classes) · `docs/decisions.md` · *(needs RA-6)* · 2h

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
- [ ] **TV-9** · Build real `features_basic_*` and `features_full_*` for A and B, upload to Drive · *(needs NI-1, RA-6, MA-3, MA-4)* · 3h
- [ ] **TV-10** · One command that rebuilds everything from raw data · `src/run_all.py` (new) · *(needs TV-9)* · 3h

## Maria · Biology features

Now
- [ ] **MA-1** · Extract Ray et al. 2024 (North India, 60 severe HA) · `data/raw/papers/Ray2024.csv` · 4h
- [ ] **MA-2** · Extract Kulkarni et al. 2021 (Karnataka, 150 HB) · `data/raw/papers/Kulkarni2021.csv` · 6h
- [x] **MA-3** · Fill FVIII and FIX domain boundaries from UniProt P00451 / P00740 · `src/features.py` (`DOMAINS`) · 3h
 HEAD
- [ ] **MA-4** · Grantham distance feature, with a test · `src/grantham.py` (new), `src/features.py`, `tests/test_grantham.py` (new) · 3h
- [x] **MA-5** · Per-residue conservation for FVIII and FIX; write the method in decisions · `data/reference/conservation_f8_f9.csv` · 7h
- [x] **MA-4** · Grantham distance feature, with a test · `src/grantham.py` (new), `src/features.py`, `tests/test_grantham.py` (new) · 3h
- [ ] **MA-5** · Per-residue conservation for FVIII and FIX; write the method in decisions · `data/reference/conservation_f8_f9.csv` · 7h
- [ ] **MA-8** · Extract Nair et al. 2014 (Mumbai, 62 HA, per-patient FVIII:C% and severity) — South Asia is on track to be all-severe, and a single-class region gets skipped by RA-7 entirely · `data/raw/papers/Nair2014.csv` · 4h

Later
- [ ] **MA-6** · Check 100 random Dataset A variants with VariantValidator; convert flagged old numbering · *(needs NI-1)* · 4h

## Peehu · Analysis and evaluation

Now
- [x] **PE-1** · Extract North Indian hemophilia B families (Haematologica, 18 families) · `data/raw/papers/NorthIndiaHB.csv` · 4h
- [x] **PE-2** · Extract Li et al. 2023 (Guangzhou, 193 HA + HB) · `data/raw/papers/Li2023.csv` · 6h
- [x] **PE-3** · Keep the country → region map up to date (others ask you to add countries) · `data/reference/region_map.csv` · 1h
- [x] **PE-4** · EDA notebooks on dummy data: class counts per gene and region, variant-type mix · `notebooks/01_eda_A.ipynb`, `02_eda_B.ipynb` (new) · 5h
- [x] **PE-5** · SHAP summary plot for Random Forest and XGBoost · `src/explain.py` (new) · 3h
- [x] **PE-6** · Per-region macro-F1 chart with CIs + basic-vs-full chart · `src/plots.py` (new) · 3h

Later
- [ ] **PE-7** · Run the EDA notebooks on real data; one-line takeaway under each plot · *(needs NI-1, RA-6)* · 3h
- [ ] **PE-8** · Run leave-one-region-out on real Dataset B; regenerate plots and SHA9d1a7b48cdfadcbce197P · *(needs TV-9, RA-7)* · 4h

## Hand-offs

| File | Made by | Needed by |
| --- | --- | --- |
| `dataset_A.csv` | NI-1 | TV-8, TV-9, MA-6, PE-7 |
| paper CSVs | everyone | RA-6 |
| `dataset_B.csv` | RA-6 | TV-9, PE-7, PE-8 |
| domains, Grantham, conservation | MA-3, MA-4, MA-5 | TV-9 |
| `features_*.csv` | TV-9 | NI-5, PE-8 |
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
