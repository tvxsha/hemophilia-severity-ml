# Decisions

Each person writes only under their own heading. Add the date to each decision.

## Rakshita

- RA-1 · 2026-12-26 · EAHAD CFVDB will not be used for Dataset B extraction. Its October 2024 usage policy permits browsing and citation, but copying, downloading, storing, publishing or redistributing database contents requires prior written permission from the CFVDB Steering Group. Since we are not obtaining this permission, its patient-level records cannot be included in our research dataset. Additionally, the case details inspected did not provide a reliable patient-level country field. Country mentioned in an associated publication may describe the study cohort as a whole and cannot automatically be assigned to individual patients. This would introduce uncertainty into the geographic labels required for our leave-one-region-out evaluation. Instead, we will extract patient-level data from other eligible published cohorts whose data can be used in accordance with their publication terms.

- RA-5 · 2026-12-28 · Zahari et al. 2018 extracted into Zahari2018.csv (50 patients: 37 F8, 13 F9) from Table 2 (F8) and Table 4 (F9). HA8, HA44 and HA50 share c.5998-1G>A and are three separate records (-048 to -050); cDNA kept as printed, hgvs_p blank, NOT validated (earlier VariantValidator check gave a reference mismatch). variant_type uses "splice" (the value in config.VARIANT_TYPES) because clean_papers silently overrides anything else; this keeps -026 (c.1443G>A, p.L481L, which the paper calls a splice-site mutation) as splice instead of the parser's "synonymous". Not extracted, listed in data/raw/paper_mappings/Zahari2018_unresolved.csv: 47 inversion patients (44 inv22, 3 inv1; counts only, no patient IDs), HA45 (two variants), HB7/HB14 (severity Moderate/Severe, TV-12), and 11 patients with Ins/Del notation needing HGVS conversion. Also excluded: 4 patients with no mutation found (HA4, HA15, HA60, HA64). Patient mapping lives in data/raw/paper_mappings/ because clean_papers reads every CSV in data/raw/papers/.

- RA-7 · Leave-one-region-out test regions and merges:

## Maria

- MA-5 · Conservation method:
- MA-6 · 2026-12-29 · VariantValidator check on Dataset A: what it found, and what it could not
  check. Ran src/check_variantvalidator.py over 100 variants sampled from dataset_A.csv with
  RANDOM_STATE, every row written to docs/variantvalidator_check_A.csv. Only 1 of the 4808 rows
  lacks a c. description, so the sample is drawn from essentially the whole dataset.
  Result: 97 accepted by VariantValidator against NM_000132.3 / NM_000133.4, 3 rejected, 0 lost to
  network errors. No legacy or mature-protein numbering was found, so NI-1's CDC conversion looks
  sound on this evidence.
  The 3 rejections are one thing, not three: c.253-?_1086+?del, c.2114-?_6429+?del and
  c.671-?_1009+?del. That is valid HGVS for a deletion whose breakpoints are unknown, and
  VariantValidator's parser will not take the ? form. Nothing to convert. They are worth knowing
  about because they carry a c. prefix, so anything assuming a c. description is machine-readable
  will trip on them.
  How much of the sample was actually protein-checked, since "no problems found" reads stronger
  than it is: the protein comparison ran on 66 of the 100. All 66 agreed. The other 34 were not
  compared at all - the 3 rejected, plus 31 that VariantValidator accepted but whose protein
  change could not be read on one side or the other. Of those 31, only 9 had no hgvs_p (splice and
  intronic variants, where there is no protein consequence to compare). The remaining 22 are
  frameshifts and indels.
  That last group is the finding. parse_protein_change in src/utils.py matches substitutions only,
  so p.(Gln241Argfs*4) returns None even though it and VariantValidator's p.(Gln241ArgfsTer4) are
  the same variant written with a different stop code. The parser feeds rel_position and domain_of
  as well as Grantham and the AlphaMissense lookup. Grantham and AlphaMissense being NaN for a
  frameshift is correct, but the position is known and currently discarded, so those rows get
  domain "none" and a NaN rel_position for no good reason. In Dataset A that is 1166 of 4808 rows,
  24%, and frameshift is the second largest variant type after missense. src/utils.py is TV-5's
  file so it has not been touched here; raised on the ma-6 PR.
  - MA-8 · 2026-12-29 · Nair et al. 2014 extraction: 63 rows for 62 patients, and three corrections.
  The roadmap says 62 and the file has 63 because patient 104 carries two mutations
  (c.6951C>G and c.2087C>T) and gets a row each. Dropping one loses a novel variant and the
  template cannot express two variants in a row, but it does mean one patient's severity is
  counted twice. The paper enrolled 71 patients; mutations were identified in 62, and the 9
  without are not in the CSV.
  Severity: 22 mild, 22 moderate, 19 severe - the point of this cohort, since it gives South Asia
  all three classes. This is also the only source so far with a per-patient FVIII:C%.
  The HGVS column was used, not the HABD column beside it. HABD is mature numbering (-19 for F8).
  Three pairs failed a codon check and were corrected:
  c.5122G>A with p.Arg1708Cys - the position is right but no Arg codon starts with G. Arg to Cys
  at codon position 1 is CGT->TGT, so the cDNA is c.5122C>T. This is the known R1689C/R1708C
  thrombin-site variant, reported as c.5122C>T elsewhere.
  c.5398C>T with p.Arg1781Cys and c.5399G>A with p.Arg1781His - codon 1781 is nt 5341-5343, not
  5398. Codon 1800 is nt 5398-5400, and CGT->TGT and CGT->CAT give Cys and His at positions 1 and
  2. So the cDNA is right and the protein needed +19: recorded as p.Arg1800Cys and p.Arg1800His.
  Worth recording how this got through a first check: both values satisfy HABD + 19, which is the
  test used initially. The paper's mature numbering was already wrong, so converting it correctly
  produced a wrong precursor value that looked internally consistent. Checking the cDNA position
  against the codon catches it; checking the +19 conversion does not.
  Two rows are still unresolved and are left as printed: patient 38 has c.6245G>C with
  p.Ile2080Asn and patient 108 has c.6296T>A with p.Ser2082Thr, and the four values cannot be
  paired consistently. c.6245G>C is position 2 of codon 2082 and AGT->ACT is Ser to Thr, so it
  belongs with p.Ser2082Thr; p.Ile2080Asn needs c.6239T>A; c.6296T>A is in codon 2099 entirely.
  Repairing by shifting would mean writing c.6239T>A, which appears nowhere in the paper, and
  deleting c.6296T>A, which is printed. Pending a decision to drop both rows or make that repair.
## Peehu

- PE-3 · 2026-12-27 · Region choices for borderline countries. Turkey/Turkiye stays in West Asia (the other option was Europe); Egypt stays in Africa and Russia in Europe. Armenia and Azerbaijan are West Asia. Mongolia is East Asia and Algeria is Africa, needed for the extra cohorts. Countries with no clear region (Cyprus, Georgia and the Central Asian countries, for example) are deliberately left unmapped: clean_papers will flag them and we decide when a cohort actually needs one. Regions are the nine in src/config.py; any merging of regions for leave-one-region-out is decided in RA-7.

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

NI-4 · 2026-12-26 · used nested grouped cv to tune model settings and evaluate performance separately. grouping keeps the same variant from appearing in both training and test sets, helping avoid data leakage. dummy data was used only to test the tuning pipeline, not to report model performance.

NI-3 · 2026-12-27 · used variant type as a simple baseline for predicting hemophilia severity. null variants are predicted as severe while other variants are assigned the most common severity among non-null variants in the training data. splice variants are not treated as null variants since their effects can vary. if no non-null variants are available in the training data the baseline falls back to the overall majority severity.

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

  - TV-5 · 2026-12-22 · The HGVS parser accepts every protein notation papers actually print, not
  just the three-letter form.
  53 cases taken verbatim from Radic 2012, Bach 2025, Jiang 2025 and Munkhuu 2024 were run
  against the parser and 10 failed. Papers do not agree on notation: one-letter codes (p.V30I),
  three-letter (p.Val30Ile), bracketed (p.(Val30Ile)), mixtures (p.(Arg1985P)), and stop written
  as *, Ter, X or the word "stop".
  The one-letter failures were the serious ones. Those rows parsed to (None, None, None), so they
  lost their reference and alternate residue, which empties delta_hydro, delta_volume,
  delta_charge and the AlphaMissense lookup. Radic 2012 alone has 41 such rows, and nothing
  anywhere reported a problem.
  Also fixed: deletions written with unknown breakpoints (c.418-?_864+?del, Bach 2025) were being
  typed as small in-frame indels rather than large deletions.
  Limitation kept deliberately: a whole-exon deletion whose protein change reads
  p.Ala173_Gly242delfs*5 (Radic 2012, case 51) cannot be told from a small frameshift by string
  alone, so extractors must set variant_type=large_deletion by hand. Recorded as a test so nobody
  rediscovers it.

- TV-13 · 2026-12-23 · clean_papers rejects variant notation that is not HGVS instead of accepting
  it quietly.
  PE-1 is the case for it. The first version of NorthIndiaHB.csv used legacy Yoshitake genomic
  numbering throughout (30105A→C), mature-protein positions, and no p. prefix. clean_papers
  reported 3 problems, none of them the real one. The second version reported 0 problems while
  still being wrong, and because variant_type had correctly been left blank for the parser to
  infer, nine missense rows came through typed as "other".
  So a paper CSV can look completely clean and be unusable. The guide helps people who read it;
  the check catches people who do not.
  Three checks, kept in src/validation.py so RA-3's dedup work in clean_papers.py does not
  collide with them: hgvs_c must start with "c." unless the variant is an inversion or large
  deletion; a non-empty hgvs_p must start with "p."; neither may hold a non-ASCII character,
  because copying out of a PDF brings the arrow (U+2192) across instead of ">".
  Verified against the real files: all 15 rows of the PE-1 submission are flagged, all 55 rows of
  Radic2012.csv pass.

- Baseline · 2026-12-23 · First end-to-end run on real Dataset A. Provisional, recorded for
  comparison — not a result, and not to be quoted.
  Measured before NI-7, so variant types were inferred rather than CDC-curated, and before
  MA-3/MA-4/MA-5, so features_full_A had no domain, Grantham or conservation columns
  (conservation was all-NaN and dropped by the imputer, so 59 columns became 58). NI-5 supersedes
  all of it.
  4,808 variants, 58 features, 5-fold StratifiedGroupKFold:
    macro-F1   logreg 0.555 | xgboost 0.545 | svm 0.528 | random_forest 0.525 | majority 0.260
    recall     (mild / moderate / severe)
      logreg         0.694 / 0.382 / 0.672
      svm            0.674 / 0.319 / 0.669
      xgboost        0.639 / 0.267 / 0.764
      random_forest  0.623 / 0.243 / 0.748
  Three things to re-check when NI-5 runs for real:
  1. Logistic regression beat both tree models, which is unusual on tabular data. Most features
     are sparse one-hots (20 reference residues, 20 alternates, 9 variant types) that linear
     models handle and trees fragment, and 4,808 rows across 58 features is small enough for the
     trees to fit noise. NI-4's tuning will say whether it survives.
  2. Moderate is the bottleneck class at 0.24-0.38 recall. It is the narrow middle band (1-5%
     factor activity) and the smallest class at 768. The trees buy their higher severe recall by
     giving up on moderate almost entirely, which is what macro-F1 punishes and why logreg wins.
     Part of this is the literature itself: studies recruit severe families (PE-1's cohort is
     severe by design), so mild and moderate are under-sampled before we touch anything.
  3. Grouping by hgvs_c does nothing on Dataset A, because every row is already a unique variant.
     It only starts mattering on Dataset B, where several patients share a variant.