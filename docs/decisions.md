# Decisions

Each person writes only under their own heading. Add the date to each decision.

## Rakshita

- RA-1 · Does EAHAD record patient country? Is export allowed?
- RA-7 · Leave-one-region-out test regions and merges:

## Maria

- MA-5 · Conservation method:

## Peehu

- PE-3 · Region choices for borderline countries (e.g. Turkey):

## Niveditha

- NI-7 · 2026-12-23 · Dataset A variant types come from the CDC's own curated Variant Type column, not inferred from HGVS.
  The inference disagreed with the CDC on about 4% of rows (frameshifts called nonsense, large
  structural changes called small indels or splice), and those are null variants, which the NI-3
  baseline depends on. Mapping: Missense, Nonsense, Frameshift, Synonymous as named; Splice site
  change → splice; Small structural change → inframe_indel; Large structural change → inversion
  if Mechanism says Inversion, large_deletion if it says Deletion, otherwise other (large
  duplications and insertions are not deletions); Promoter, 5'UTR and 3'UTR → other.
  Capitalisation differs inside CHBMP, so matching is case-insensitive.
  Result (4,808 variants): missense 2,244, frameshift 1,171, nonsense 537, splice 427,
  large_deletion 204, inframe_indel 105, other 87, synonymous 28, inversion 5.
  Dataset B still infers types from HGVS (extraction guide, step 6), so A and B get their types
  from different sources.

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

- TV-8 · 2026-12-24 · AlphaMissense covers 2,239 of 2,244 missense variants in Dataset A (99.8%),
  against a 90% target. F8 1,610/1,611 and F9 629/633. Checked with
  `python -m src.check_alphamissense`, which uses the same lookup key as `features.py`.
  Rerun after NI-7 moved Dataset A's variant types to the CDC's curated column. The earlier
  figure (2,245/2,246, 99.96%) was measured against inferred types. Coverage reads lower because
  the measurement got more accurate, not the data worse: four F9 missense variants that the
  parser used to drop into `other` are now counted as missense, and counted as unscored.
  All 5 misses are errors in the CDC files, not in our pipeline. Each is confirmed by working
  the stated cDNA change through the genetic code:
    - CHAMP, F8  c.6910G>A  p.(Gln2304Arg)  -> should be p.(Gly2304Arg). Codon 2304 starts at
      c.6910; Gln codons begin with C, so a G>A there is impossible, and GGA->AGA gives the
      reported Arg. AlphaMissense and UniProt both have Gly at 2304.
    - CHBMP, F9  c.873G>T   p.(Glu291As)    -> p.(Glu291Asp)   ("Asp" truncated)
    - CHBMP, F9  c.1005C>G  p.(Cvs335Trp)   -> p.(Cys335Trp)   ("Cys" mistyped)
    - CHBMP, F9  c.1123C>A  p.(Pro375The)   -> p.(Pro375Thr)   ("Thr" mistyped)
    - CHBMP, F9  c.236A>G   p.(Glu79Glyf)   -> p.(Glu79Gly)    (stray "f")
  The four CHBMP ones are all single-character slips in the HGVS Protein Name column, which
  suggests a transcription problem in that column rather than four independent mistakes.
  Left uncorrected in our pipeline -- we do not silently rewrite a source database, and
  `am_missing` flags all five. Submitted to CDC via the Submission Form tab of each file.
  Note: missense is 2,244 of 4,808 rows, so am_score is absent for 53% of Dataset A by
  construction.