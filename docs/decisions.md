# Decisions

Each person writes only under their own heading. Add the date to each decision.

## Rakshita

- RA-1 · Does EAHAD record patient country? Is export allowed?
- RA-7 · Leave-one-region-out test regions and merges:

## Maria

- MA-5 · Conservation method:

## Peehu

- PE-3 · 2026-12-27 · Region choices for borderline countries. Turkey/Turkiye stays in West Asia (the other option was Europe); Egypt stays in Africa and Russia in Europe. Armenia and Azerbaijan are West Asia. Mongolia is East Asia and Algeria is Africa, needed for the extra cohorts. Countries with no clear region (Cyprus, Georgia and the Central Asian countries, for example) are deliberately left unmapped: clean_papers will flag them and we decide when a cohort actually needs one. Regions are the nine in src/config.py; any merging of regions for leave-one-region-out is decided in RA-7.

## Niveditha

## Tvisha

- TV-12 · 2026-12-23 · Variants reported at more than one severity are dropped, not resolved to one class.
  CHAMP and CHBMP record severity as reported across patients, so some values read
  "Moderate/Severe", "Mild/Moderate" or "Variable". The word order carries no meaning —
  CHBMP holds both "Severe/Moderate" (18 rows) and "Moderate/Severe" (3 rows) — so taking
  the first word labelled the same finding two different ways in one file. A variant with
  no single true label is dropped: `normalise_severity` returns NaN and `clean_cdc.py`
  already drops rows with no severity.
  Cost: 126 F8 and 29 F9 discordant variants, plus 10 CHBMP "Variable". Dataset A keeps
  3,652 F8 and 1,156 F9 labelled variants, 4,808 in total.
  For the report: these are precisely the variants where genotype does not determine
  phenotype, which is part of what the project is studying — worth naming as an exclusion
  rather than hiding.

- TV-8 · 2026-12-23 · AlphaMissense covers 2,245 of 2,246 missense variants in Dataset A (99.96%), against a 90% target.
  F8 1,616/1,617 and F9 629/629. Checked with `python -m src.check_alphamissense`, which uses the
  same lookup key as `features.py`, so this is the coverage the model actually gets.
  The one miss, F8 `c.6910G>A p.(Gln2304Arg)`, is an error in CHAMP: codon 2304 starts at c.6910,
  Gln codons begin with C, and GGA→AGA gives the reported Arg — so it should read p.(Gly2304Arg).
  AlphaMissense and UniProt both have Gly there. Left uncorrected in our pipeline; `am_missing`
  flags it. Worth submitting via the CHAMP Submission Form tab.
  Note: missense is 2,246 of 4,808 rows, so am_score is absent for 53% of Dataset A by construction.