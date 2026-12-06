# Roadmap

Project: **ML Based Analysis of Disease Causing Genetic Variants of Hemophilia Across Different Regions**
Team: Niveditha, Rakshita, Tvisha, Maria, Peehu · Guide: Dr. Nivitha K

**Everyone starts today.** The work is split into three sprints:

| Sprint | What happens | Waiting on teammates? |
| --- | --- | --- |
| **Sprint 1** | Everyone collects data **and** writes their code at the same time | **No.** Every Sprint 1 task can start today |
| **Sprint 2** | Real data replaces dummy data; everyone reruns their own code | Only on Sprint 1 outputs, which already exist by then |
| **Sprint 3** | Report and slides | On Sprint 2 results |

Each member has about **35 hours** of work. Owners are a first proposal: swap tasks in a PR if you want to.

## Why nobody has to wait

1. **Everyone extracts papers.** Data collection is the slowest part, so it is split five ways instead of given to one person.
2. **Code is written against dummy data.** `python -m src.make_dummy_data` makes a fake table in the real format. Models, plots, SHAP and EDA notebooks are built and tested on it now; in Sprint 2 the same code is pointed at the real file.
3. **The file formats are fixed.** Paper CSVs follow `templates/paper_extraction_template.csv`, features follow `src/features.py`. As long as everyone sticks to them, pieces fit together without waiting.
4. **Everyone checks their own data.** Each extractor validates their own CSV, so no one person becomes a checkpoint.

The only thing to do first: **Tvisha pushes the repo skeleton today** (about 1 hour). Paper extraction does not need the repo, so everyone can start reading their paper right away.

## At a glance

| Member | Sprint 1: start today | Sprint 2: run on real data | Sprint 3 | Hours |
| --- | --- | --- | --- | --- |
| Niveditha | CDC data → Dataset A; extract Atik 2020; baseline + tuning code | Final model comparison on Dataset A | Report + slides | 35 |
| Rakshita | EAHAD access; extract CDC US HB cohort; dedup code; SMOTE option | Merge all papers → Dataset B; pick test regions | Report + slides | 35 |
| Tvisha | Repo; AlphaMissense; find + extract new cohorts; parser tests; confusion matrices | AlphaMissense check; real features; `run_all.py` | Report + slides | 36 |
| Maria | Extract Ray 2024 + Kulkarni 2021; protein domains; Grantham; conservation | HGVS check on Dataset A sample | Report + slides | 35 |
| Peehu | Extract North India HB + Li 2023; region map; EDA notebooks, SHAP and plot scripts on dummy | EDA on real data; leave-one-region-out | Report + slides | 35 |

| Status | Meaning |
| --- | --- |
| 🟢 Start now | No dependency on anyone. |
| ⏳ Starts when | Needs an output listed in **Hand-offs**; by then your code is already written. |
| ✅ Done | Merged into `main`. Update the status in the same PR. |

---

## Sprint 1 · Everyone, starting today

Every task in this sprint is 🟢. Do the setup task first (once Tvisha has pushed), then any order.

| ID | Task | Owner | Hours |
| --- | --- | --- | --- |
| ALL-0 | Clone the repo, create `.venv`, `pip install -r requirements.txt`, run `pytest` and the dummy pipeline from the README | Everyone | 1 each |

**Done when:** you post a screenshot of `python -m src.loro ...` finishing on dummy data in the group chat.

### Niveditha · Dataset A and model training

| ID | Task | Hours | Done when |
| --- | --- | --- | --- |
| NI-1 | Download CHAMP (F8) and CHBMP (F9) from https://www.cdc.gov/hemophilia/mutation-project into `data/raw/cdc/` (and the team Drive). Run `python -m src.clean_cdc --inspect`, fill `COLUMN_MAP`, run `python -m src.clean_cdc`. Check 20 random rows of `dataset_A.csv` against the Excel files | 9 | `dataset_A.csv` builds; class and variant-type counts pasted in the PR; `dataset_A.csv` uploaded to the Drive |
| NI-2 | Extract **Atik et al. 2020** (Turkey, 270 HA) → `data/raw/papers/Atik2020.csv`, including your own HGVS check (see the extraction guide) | 6 | `clean_papers` shows 0 problems for the file |
| NI-3 | Add the **variant-type rule** baseline to `src/models.py`: nonsense, frameshift, inversion and large deletion → severe; everything else → most common missense class | 3 | Appears in `train.py` output on dummy data |
| NI-4 | Add hyperparameter tuning to `src/train.py`: `GridSearchCV` with an inner 3-fold `StratifiedGroupKFold` **inside** each outer training fold. Grids are in the review report, Section 3.2 | 5 | Runs on dummy data; best parameters saved per fold |

### Rakshita · Dataset B and data quality

| ID | Task | Hours | Done when |
| --- | --- | --- | --- |
| RA-1 | Open the EAHAD F8 and F9 databases (dbs.eahad.org). Find out (a) whether patient country is recorded and (b) whether data can be downloaded. If not, email the curator for an academic export. **Do not scrape**: the site forbids it | 3 | Answers written under **Decisions** |
| RA-2 | Extract the **CDC US hemophilia B cohort** (229 patients) → `CDC_HB_US.csv`, including your own HGVS check | 5 | `clean_papers` shows 0 problems for the file |
| RA-3 | Add a dedup step to `src/clean_papers.py`: the same patient can appear in EAHAD and in a paper. Match on gene + `hgvs_c` + country and keep one row; print how many were dropped. Test it with a small CSV of made-up duplicate rows | 3 | A test in `tests/` passes |
| RA-4 | Add a `--smote` flag to `src/train.py` using an `imblearn` pipeline, so SMOTE runs **only on training folds** | 3 | Runs on dummy data with and without the flag |
| RA-5 | If EAHAD gives country data: convert it to `EAHAD_F8.csv` / `EAHAD_F9.csv` in the template format. **If not:** extract one of the extra cohorts Tvisha finds in TV-3 instead | 6 | `clean_papers` shows 0 problems for the file(s) |

### Tvisha · Repo, features and AlphaMissense

| ID | Task | Hours | Done when |
| --- | --- | --- | --- |
| TV-1 | Create the GitHub repo, push the skeleton, add the other four as collaborators, create the team Drive folder `hemophilia-ml-data/` (`cdc/`, `eahad/`, `alphamissense/`, `processed/`) | 2 | Everyone can clone (**do this today**) |
| TV-2 | Download `AlphaMissense_aa_substitutions.tsv.gz` from https://zenodo.org/records/10813168, run `python -m src.extract_alphamissense`, commit `data/reference/alphamissense_f8_f9.csv` | 2 | File committed with rows for P00451 and P00740 |
| TV-3 | Find at least 3 more non-European cohorts with a **per-patient** table of variant + severity or factor level (try Malaysia, Thailand, Iran, Pakistan, Brazil, Egypt). List them under **Extra cohorts** below | 4 | 3+ papers listed with links |
| TV-4 | Extract one of the cohorts from TV-3, including your own HGVS check | 4 | `clean_papers` shows 0 problems for the file |
| TV-5 | Add 30+ real variants to `tests/test_utils.py` with their known type and protein change. Take them from any of our papers' tables. Fix the parser for formats that fail | 4 | `pytest` passes with 30+ new cases |
| TV-6 | Save a confusion matrix and per-class recall for each model in `src/train.py` | 2 | Files appear in `results/` on dummy data |
| TV-7 | Review PRs (ongoing): scripts still run, nothing from `data/raw/cdc/`, `eahad/` or `alphamissense/` is committed | 2 | – |

### Maria · Biology features

| ID | Task | Hours | Done when |
| --- | --- | --- | --- |
| MA-1 | Extract **Ray et al. 2024** (North India, 60 severe HA) → `Ray2024.csv`, including your own HGVS check | 4 | `clean_papers` shows 0 problems for the file |
| MA-2 | Extract **Kulkarni et al. 2021** (Karnataka, 150 HB) → `Kulkarni2021.csv`, including your own HGVS check | 6 | `clean_papers` shows 0 problems for the file |
| MA-3 | Fill `DOMAINS` in `src/features.py` with FVIII (A1, A2, B, A3, C1, C2 and the acidic regions) and FIX (Gla, EGF1, EGF2, activation peptide, serine protease) boundaries from UniProt P00451 and P00740, in precursor numbering | 3 | Dummy features show `domain_*` columns filled |
| MA-4 | Add a Grantham distance feature to `basic_features()` in `src/features.py`, with a test | 3 | `pytest` passes; column appears in features |
| MA-5 | Per-residue conservation for FVIII and FIX → `data/reference/conservation_f8_f9.csv` (`gene,position,conservation`). Pick a method (ConSurf, or ortholog alignment with Clustal Omega) and write it under **Decisions** | 7 | `features.py` reports conservation matched on dummy data |

### Peehu · Analysis and evaluation

| ID | Task | Hours | Done when |
| --- | --- | --- | --- |
| PE-1 | Extract the **North Indian hemophilia B families** (Haematologica, 18 families) → `NorthIndiaHB.csv`, including your own HGVS check | 4 | `clean_papers` shows 0 problems for the file |
| PE-2 | Extract **Li et al. 2023** (Guangzhou, 193 HA + HB) → `Li2023.csv`, including your own HGVS check | 6 | `clean_papers` shows 0 problems for the file |
| PE-3 | Add any missing countries to `data/reference/region_map.csv`; write borderline choices (e.g. Turkey = West Asia) under **Decisions** | 1 | – |
| PE-4 | Build `notebooks/01_eda_A.ipynb` and `02_eda_B.ipynb` on `dummy_master.csv`: class counts per gene and per region, variant-type mix per region, missing values. Put the file path in one cell at the top so it can be swapped later | 5 | Both notebooks run top to bottom on dummy data |
| PE-5 | `src/explain.py`: SHAP summary plot for the Random Forest and XGBoost models | 3 | Plot saved in `results/` from dummy data |
| PE-6 | `src/plots.py`: per-region macro-F1 bar chart with CI whiskers (from `results/loro_*.csv`), and a basic-vs-full features chart | 3 | Both charts saved from dummy results |

---

## Hand-offs between Sprint 1 and Sprint 2

These are the only points where one person's output feeds another's work.

| Output | Made by | Used by |
| --- | --- | --- |
| `dataset_A.csv` | Niveditha (NI-1) | Tvisha (TV-8, TV-9), Maria (MA-6), Peehu (PE-7) |
| All paper CSVs in `data/raw/papers/` | Everyone | Rakshita (RA-6) |
| `dataset_B.csv` | Rakshita (RA-6) | Tvisha (TV-9), Peehu (PE-7, PE-8) |
| Domains, Grantham, conservation | Maria (MA-3 to MA-5) | Tvisha (TV-9) |
| `alphamissense_f8_f9.csv` | Tvisha (TV-2) | Tvisha (TV-8) |
| `features_*_A.csv`, `features_*_B.csv` | Tvisha (TV-9) | Niveditha (NI-5), Peehu (PE-8) |

Share generated CSVs through the team Drive `processed/` folder, since git ignores them. Post in the group chat when you upload one.

---

## Sprint 2 · Rerun on real data

By now your code already works on dummy data, so each task is mostly running it on the real file and checking the output.

| ID | Task | Owner | Hours | Starts when |
| --- | --- | --- | --- | --- |
| NI-5 | Final runs on real Dataset A: basic vs full features, all variants vs `--missense-only`. Commit the table as `results/summary_A.md` (model × feature set × subset, macro-F1 ± std) | Niveditha | 4 | ⏳ TV-9 |
| RA-6 | Run `python -m src.clean_papers` on all paper CSVs with dedup on; send any leftover problems back to the extractor; upload `dataset_B.csv` | Rakshita | 5 | ⏳ paper CSVs merged |
| RA-7 | Decide the leave-one-region-out test regions: each needs ≥ 30 records and ≥ 2 severity classes (`MIN_REGION_RECORDS`). Merge small regions; write it under **Decisions** | Rakshita | 2 | ⏳ RA-6 |
| TV-8 | Check the AlphaMissense merge on Dataset A: at least 90% of missense rows should get an `am_score`. If not, find out why (numbering, transcript) and fix it | Tvisha | 3 | ⏳ NI-1 |
| TV-9 | Build `features_basic_*` and `features_full_*` for A and B; confirm no meta column (region, source) leaks into `X`; upload them | Tvisha | 3 | ⏳ NI-1, RA-6, MA-3 to MA-5 |
| TV-10 | `src/run_all.py`: one command that rebuilds every dataset, feature file and result from raw data | Tvisha | 3 | ⏳ TV-9 |
| MA-6 | Check 100 random Dataset A variants with VariantValidator; convert any old (mature-protein) numbering that extractors flagged | Maria | 4 | ⏳ NI-1 |
| PE-7 | Point the EDA notebooks at the real Datasets A and B; write a one-line takeaway under each plot | Peehu | 3 | ⏳ NI-1, RA-6 |
| PE-8 | Run `src/loro.py` on real Dataset B with basic and full features; regenerate the plots and SHAP; report each region's macro-F1 with its CI and the drop from the pooled score | Peehu | 4 | ⏳ TV-9, RA-7 |

---

## Sprint 3 · Report and slides

| Member | Report sections | Hours |
| --- | --- | --- |
| Niveditha | Dataset A, models, pooled results | 5 |
| Rakshita | Dataset B curation, regional results | 5 |
| Tvisha | System architecture, feature engineering | 4 |
| Maria | Biology background; does the model agree with known biology (e.g. B-domain variants milder)? | 5 |
| Peehu | Introduction, literature review, evaluation method, conclusion | 3 |

Plus **2 hours each** for the final slides and viva practice.

---

## Hours check

| Member | Sprint 1 | Sprint 2 | Sprint 3 | Total |
| --- | --- | --- | --- | --- |
| Niveditha | 24 | 4 | 7 | 35 |
| Rakshita | 21 | 7 | 7 | 35 |
| Tvisha | 21 | 9 | 6 | 36 |
| Maria | 24 | 4 | 7 | 35 |
| Peehu | 23 | 7 | 5 | 35 |

---

## How to extract a paper

1. Copy `templates/paper_extraction_template.csv` to `data/raw/papers/<FirstAuthorYear>.csv` and delete the example row.
2. One row per **patient** (not per variant). If the paper says "variant X was found in 4 patients", add 4 rows.
3. `record_id`: `<FirstAuthorYear>-001`, `-002`, …
4. `gene`: `F8` or `F9`.
5. `hgvs_c` and `hgvs_p`: copy exactly as printed. If the paper uses old (mature-protein) numbering, write it in `hgvs_p` and say so in the PR; Maria converts these in MA-6.
6. `variant_type`: leave blank unless it is an **inversion** (write `inversion`, and `inv22` or `inv1` in `hgvs_c`) or a **large deletion** (write `large_deletion`).
7. `factor_level_pct`: the FVIII/FIX activity in % if given (`<1` is fine). The script derives severity from it.
8. `severity`: as written in the paper. Used only when no factor level is given.
9. `country`: the patients' country. Leave `region` blank; the script fills it.
10. `source`: same as the file name. `reference`: the DOI.
11. **Your own HGVS check:** paste each distinct `hgvs_c` into VariantValidator (https://variantvalidator.org) with transcript `NM_000132.3` (F8) or `NM_000133.4` (F9). Fix typos; note anything it rejects in the PR.
12. Run `python -m src.clean_papers` and fix everything listed for your file in `data/processed/dataset_B_problems.csv`.
13. Ask one teammate to spot-check 10 of your rows against the paper before merging.

## Extra cohorts

Filled in by Tvisha (TV-3). Anyone who finishes early can take one.

| Paper | Country | Patients | Link | Taken by |
| --- | --- | --- | --- | --- |
| | | | | |

---

## Git workflow

- One branch per task, named after its ID: `ni-2-atik2020`, `ma-3-domains`.
- Open a PR into `main`; at least one other member reviews it.
- In the same PR, mark the task ✅ Done in this file.
- Never commit files from `data/raw/cdc/`, `data/raw/eahad/` or `data/raw/alphamissense/` (`.gitignore` blocks them). Raw and generated files go in the Drive folder.
- Before pushing: `pytest` passes and the dummy pipeline still runs.

---

## Decisions

Write each decision here with the date and who made it.

- *(RA-1) Does EAHAD record country? Is export allowed?*
- *(PE-3) Region assignments for borderline countries:*
- *(RA-7) Leave-one-region-out test regions and merges:*
- *(MA-5) Conservation method:*