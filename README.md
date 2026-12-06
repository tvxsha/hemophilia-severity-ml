# Hemophilia Severity ML

**ML Based Analysis of Disease Causing Genetic Variants of Hemophilia Across Different Regions**
BACSE291 Innovative Design Project · Project ID 20768IDP01 · Guide: Dr. Nivitha K

We predict hemophilia severity (mild / moderate / severe) from F8 and F9 variants, and test whether
the models still work on geographic regions they never saw during training (leave-one-region-out).

Work plan and who does what: **[ROADMAP.md](ROADMAP.md)**

## Setup (Windows, VS Code)

```powershell
git clone https://github.com/<owner>/hemophilia-severity-ml.git
cd hemophilia-severity-ml
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
pytest
```

If PowerShell refuses to run `activate`, run this once and try again:
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`

In VS Code: `Ctrl+Shift+P` → **Python: Select Interpreter** → pick `.venv`.

## Try the pipeline on fake data

Always run scripts from the repo root with `python -m src.<script>`.

```powershell
python -m src.make_dummy_data
python -m src.features --input data/processed/dummy_master.csv --name dummy
python -m src.train --features data/processed/features_full_dummy.csv
python -m src.loro --features data/processed/features_full_dummy.csv
```

The dummy rows are random. Use them to build and test code, never to report results.

## Real pipeline

| Step | Command | Output |
| --- | --- | --- |
| 1. Dataset A | `python -m src.clean_cdc` | `data/processed/dataset_A.csv` |
| 2. Dataset B | `python -m src.clean_papers` | `data/processed/dataset_B.csv` |
| 3. AlphaMissense | `python -m src.extract_alphamissense` | `data/reference/alphamissense_f8_f9.csv` |
| 4. Features | `python -m src.features --input data/processed/dataset_A.csv --name A` (same for B) | `features_basic_A.csv`, `features_full_A.csv` |
| 5. Model comparison | `python -m src.train --features data/processed/features_full_A.csv` | `results/cv_*.csv` |
| 6. Regional test | `python -m src.loro --features data/processed/features_full_B.csv` | `results/loro_*.csv` |

## Folder layout

```
data/raw/cdc/            CHAMP.xlsx, CHBMP.xlsx            (not in git, team Drive)
data/raw/eahad/          EAHAD exports                     (not in git, team Drive)
data/raw/alphamissense/  AlphaMissense_aa_substitutions    (not in git, team Drive)
data/raw/papers/         one CSV per paper, typed by us    (in git)
data/reference/          region_map.csv, small lookup files (in git)
data/processed/          generated datasets and features   (not in git, rebuild with scripts)
src/                     all code
tests/                   pytest tests
notebooks/               EDA notebooks
results/                 generated results                 (not in git)
templates/               paper_extraction_template.csv
```