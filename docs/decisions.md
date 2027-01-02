# Decisions

Each person writes only under their own heading. Add the date to each decision.

## Rakshita

- RA-1 · 2026-12-26 · EAHAD CFVDB will not be used for Dataset B extraction. Its October 2024 usage policy permits browsing and citation, but copying, downloading, storing, publishing or redistributing database contents requires prior written permission from the CFVDB Steering Group. Since we are not obtaining this permission, its patient-level records cannot be included in our research dataset. Additionally, the case details inspected did not provide a reliable patient-level country field. Country mentioned in an associated publication may describe the study cohort as a whole and cannot automatically be assigned to individual patients. This would introduce uncertainty into the geographic labels required for our leave-one-region-out evaluation. Instead, we will extract patient-level data from other eligible published cohorts whose data can be used in accordance with their publication terms.

- RA-5 · 2026-12-28 · Zahari et al. 2018 extracted into Zahari2018.csv (50 patients: 37 F8, 13 F9) from Table 2 (F8) and Table 4 (F9). HA8, HA44 and HA50 share c.5998-1G>A and are three separate records (-048 to -050); cDNA kept as printed, hgvs_p blank, NOT validated (earlier VariantValidator check gave a reference mismatch). variant_type uses "splice" (the value in config.VARIANT_TYPES) because clean_papers silently overrides anything else; this keeps -026 (c.1443G>A, p.L481L, which the paper calls a splice-site mutation) as splice instead of the parser's "synonymous". Not extracted, listed in data/raw/paper_mappings/Zahari2018_unresolved.csv: 47 inversion patients (44 inv22, 3 inv1; counts only, no patient IDs), HA45 (two variants), HB7/HB14 (severity Moderate/Severe, TV-12), and 11 patients with Ins/Del notation needing HGVS conversion. Also excluded: 4 patients with no mutation found (HA4, HA15, HA60, HA64). Patient mapping lives in data/raw/paper_mappings/ because clean_papers reads every CSV in data/raw/papers/.

- RA-7 · Leave-one-region-out test regions and merges:

## Maria
- MA-2 · 2026-12-28 · Kulkarni et al. 2021 extraction: where the other 60 patients went, and two
  notation corrections. The paper studies 150 HB patients but reports an F9 mutation in only 90 of
  them (60%); the remaining 60 had no mutation identified, so per the extraction guide they are not
  in the CSV. The 90 split 15 mild / 26 moderate / 49 severe, which matches the paper's own
  statement that 15, 26 and 49 patients per severity group carried mutations - a useful check,
  since the rows were not built from that sentence.
  There is no per-patient table in this paper. Table 3 gives, for each mutation, the m/M/S counts
  and each patient's individual FIX concentration, so one listed concentration becomes one row.
  Two pairs in Table 2 contradict the genetic code and were corrected rather than transcribed:
  c.304C>T with p.Cys102Arg has reference and alternate swapped - c.304 is position 1 of codon 102
  and no Cys codon starts with C, while CGT->TGT is Arg->Cys. Recorded as p.Arg102Cys. 2 patients.
  c.314A>G with p.Gly143Arg cannot both be right, since c.314 is in codon 105. The genomic column
  decides it: within an exon the genomic and cDNA positions must move together, and they do exactly
  for exons 2, 6 and 8, but exon 5 gives +42 genomic against +156 cDNA. c.470G>A / p.Cys157Tyr is
  self-consistent, so its exon-5 partner should be near c.428, which falls inside codon 143. So the
  protein position is right and the cDNA was wrong. Recorded as c.427G>A, which gives GGA->AGA =
  Gly143Arg. 4 patients. This is an inference, not something the paper states.
  Two further inconsistencies were left alone because they do not affect any row: Table 2 gives
  c.198A>T a frequency of 12 against Table 3's 11 patients, and c.*1110A>G 3 against 4. Both tables
  still total 90, so the errors cancel. Table 3 was followed throughout, as the only source of
  patient-level values.
- MA-5 · 2026-12-28 · Conservation method. Per-residue conservation for FVIII and FIX is built by
  src/build_conservation.py and written to data/reference/conservation_f8_f9.csv. Needs biopython.
  Orthologs come from UniProt, queried by gene symbol and taxon ID for eleven vertebrates: human,
  chimpanzee, mouse, rat, dog, cattle, pig, rabbit, chicken, frog, zebrafish. No accession is
  hard-coded, so re-running picks up curation changes. Swiss-Prot is preferred; where a species has
  no reviewed entry the script falls back to TrEMBL, skipping anything marked (Fragment) and
  anything more than 20% off human length, which keeps out predicted partial sequences.
  Each ortholog is aligned to the human sequence with a global pairwise alignment (BLOSUM62, gap
  open -11, extend -1, end gaps free) rather than a full multiple alignment. We only ever need
  scores indexed by human precursor position, which is what HGVS p. and the DOMAINS table use, and
  this way the repo needs no external aligner. End gaps are free because termini are ragged across
  species. Verified on synthetic sequences that substitutions land on the right human positions and
  that an indel leaves positions unscored rather than shifting everything downstream.
  Score is 1 - H/ln(20), H being the Shannon entropy of the residues in that column with gaps
  excluded. 1 means every ortholog carries the human residue.
    Known limitation, worth knowing before anyone reads the column: the number of sequences
  aligning at a position sets the floor of the scale there, at 1 - ln(n)/ln(20). n is per
  position, not per gene - a gap in one ortholog drops that column - so F8 runs 5-8 and F9 runs
  5-11 and the floor moves row to row. In practice it is mild: 84% of F8 and 86% of F9 positions
  are at full coverage and no position sits within 0.05 of its own floor. But it does mean two
  conservation values are not strictly comparable when they rest on different numbers of
  sequences, and F9 reaches a lower floor than F8 overall because more species have a
  full-length F9 on file - F8 is 2351 residues with a long, poorly conserved B domain.
  n_seqs is written per position so this can be checked, but it is a CSV-level diagnostic only:
  features.py reads gene, position and conservation, so n_seqs does not reach the model and
  nothing downstream can currently condition on it. If we want it to, it has to be added as a
  feature in TV-9.

- MA-6 · 2026-12-29 · VariantValidator check on Dataset A: 100 random variants, what was actually
  compared, and two real disagreements.
  Result: 97 accepted, 3 rejected, 0 not checked. The 3 rejections are expected rather than
  errors: they are CHAMP's exon-deletion convention, for example c.253-?_1086+?del, which
  VariantValidator will not parse because the breakpoints are unknown. They are listed in
  docs/variantvalidator_check_A.csv with the warning text returned.
  The protein comparison ran on 66 of the 100, and all 66 agreed. 66 is the number to quote, not
  100 - "no protein mismatches" stated over the full sample would be false.
  The other 34 were never compared, because protein_agrees() returns None whenever
  parse_protein_change cannot read either side. A hand check of those 34 during review (Tvisha)
  breaks down as: 19 notation-only, the same variant written two ways (fs*32 against fsTer32);
  9 splice variants with no protein description on either side; 1 large deletion VariantValidator
  will not predict a protein change for; and 2 real disagreements that the None return hid.
  The two:
  A02933, c.6672_6674del, ours p.(Ser2225*), VariantValidator p.(Ser2225del). VariantValidator is
  right. A 3 bp in-frame deletion removes one residue and cannot create a stop codon, so this row
  is a CHAMP typing error - recorded as nonsense when it is an inframe_indel. That matters beyond
  the protein column, because variant_type is a model feature.
  A00024, c.25_27del, ours p.(Phe9del), VariantValidator p.(Phe10del). VariantValidator is right
  again, by the HGVS 3' rule. F8's signal peptide is MQIELSTCFFLCLLRFCFS, so residues 9 and 10 are
  both Phe, and a deletion inside a repeat is reported at the 3'-most position.
  Neither is fixed in this PR: both rows come from the CHAMP source data, which is not a file this
  task owns. Raised so the typing fix lands in one place rather than being patched here.
  On the tool itself: protein_agrees() returns None rather than False when the spellings cannot be
  compared, so notation differences do not inflate the mismatch count - though as above, that also
  means genuine differences can hide among them, which is why the 34 needed a hand check. The
  output goes to docs/ and not data/processed/, because data/processed/*.csv is gitignored and a
  run written there would never appear in a PR. PAUSE = 1.0 second between requests, since
  VariantValidator is a free public API with no key. tests/test_variantvalidator.py pins
  interpret() against recorded response shapes - accepted, warning-only, empty, HTTP error,
  timeout - so the tests do not call the live API.
  
- MA-8 · 2026-12-29 · Nair et al. 2014 extraction: 61 rows for 60 patients, three corrections,
  and two rows dropped.
  The paper enrolled 71 patients and identified mutations in 62. Two of those 62 are dropped
  below, leaving 60. The row count is 61 rather than 60 because patient 104 carries two mutations
  (c.6951C>G and c.2087C>T) and gets a row each. The template cannot express two variants in one
  row, and dropping one would lose a novel variant. It does mean that patient's severity is
  counted twice, which is fine for variant-level work but matters for anything per-patient.
  Severity: 20 mild, 22 moderate, 19 severe - the point of this cohort, since it gives South Asia
  all three classes. It is also the only source so far with a per-patient FVIII:C%.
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
  Two rows were dropped rather than repaired: patient 38 (c.6245G>C with p.Ile2080Asn) and
  patient 108 (c.6296T>A with p.Ser2082Thr), both mild. The four values cannot be paired
  consistently. c.6245G>C is position 2 of codon 2082 and AGT->ACT is Ser to Thr, so it belongs
  with p.Ser2082Thr; p.Ile2080Asn would need c.6239T>A; c.6296T>A falls in codon 2099 entirely.
  Repairing by shifting would mean writing c.6239T>A, which appears nowhere in the paper, and
  deleting c.6296T>A, which is printed in it. Keeping them would put two records into the model
  whose protein position drives domain, conservation, rel_position and Grantham off a wrong
  number. Same policy as TV-12's discordant severity and the Zahari Moderate/Severe rows: 2 of
  488 is a cheap price for not carrying values we cannot trust.

  - MA-9 · 2027-01-02 · Discordance and cutoff sensitivity, run on the paper CSVs rather than
  dataset_B, and one measurement trap worth recording.
  Run from notebooks/03_discordance.ipynb over all 11 paper CSVs: 552 rows, 377 with a factor
  level. This does not wait on RA-6 because dataset_B is built from these same files; the counts
  will move slightly once dedup and region mapping are applied, so the notebook should be rerun
  against dataset_B when RA-6 lands.
  Almost half the factor levels are not measurements. 178 of the 377 are censored: 163 written
  "<1" and 15 written "<0.01". parse_factor_level stores "<x" as x/2, so every "<1" becomes
  exactly 0.5. Nothing in the pipeline is wrong today - under the real 1% cutoff anything in
  [0, 1) is severe whatever you impute - but the constant becomes load-bearing the moment the
  cutoff moves.
  That is the trap in the ±0.5% test. Run naively over all 377 rows, a -0.5% shift appears to
  reclassify 51.5% of patients, because 0.5 < 0.5 is false and all 163 "<1" rows flip to moderate
  in one block. That number measures the imputation constant, not the data. Run on the 199
  genuinely measured values instead: -0.5% moves 31 rows (15.6%, 22 severe->moderate and
  9 moderate->mild), +0.5% moves 3 (1.5%).
  For the censored rows the honest answer at -0.5% is not a reclassification at all: 163 become
  indeterminate. A paper reporting "<1%" does not say whether that patient is above or below 0.5%,
  and calling them moderate would be inventing a measurement. At +0.5% all 178 stay certainly
  severe.
  So the labels are robust to raising the cutoff and fragile to lowering it. That asymmetry is
  structural rather than a property of this sample: the severe class is packed against the lower
  boundary, so it has far more to lose downward than upward.
  Discordance by variant type: 10 of 134 null-type variants (inversion, nonsense, frameshift,
  large deletion) are not severe, 7.5%. NI-3's baseline rule is therefore right about 124 of 134.
  Four inversions in Li 2023: three inv22 at FVIII:C 10, 6.6 and 2.6, plus one inv1 at 8. Two
  frameshifts in Elmahmoudi 2012 (c.2236dup at 12.5, c.3870dup at 1.6). Four Zahari 2018 rows
  labelled moderate with no factor level at all (c.2696del, c.40del, c.1135C>T, c.161_162del).
  Two corrections to how the task was written. The Li 2023 rows are not mislabelled: their
  severity cell is blank, and clean_papers derives the class from the factor level, which gives
  exactly the 2 mild and 1 moderate that the paper's own Table 1 reports for its 52 inv22
  patients. And there are four inversion rows, not three - Li2023-086 is an intron 1 inversion and
  belongs with them.
  Li et al. discuss all four directly (their Table 4). They note the usual explanations are
  residual activity from prior transfusion or an inaccurate assay, but record that FVIII:C was
  measured before any exogenous FVIII and that retesting was not possible, and raise an undetected
  rearrangement preserving the reading frame as an alternative.
  What this means for the model: the severe class is partly defined by an assay floor that many of
  these cohorts could not measure past, so any metric rewarding separation of severe from moderate
  is scoring partly on where each laboratory's detection limit sat. That is an argument for the
  ordinal metrics in MA-10 rather than macro-F1 alone.

## Peehu

- PE-3 · 2026-12-27 · Region choices for borderline countries. Turkey/Turkiye stays in West Asia (the other option was Europe); Egypt stays in Africa and Russia in Europe. Armenia and Azerbaijan are West Asia. Mongolia is East Asia and Algeria is Africa, needed for the extra cohorts. Countries with no clear region (Cyprus, Georgia and the Central Asian countries, for example) are deliberately left unmapped: clean_papers will flag them and we decide when a cohort actually needs one. Regions are the nine in src/config.py; any merging of regions for leave-one-region-out is decided in RA-7.

- PE-9 · 2026-12-30 · Elmahmoudi et al. 2012 (Tunisia, F8): 28 rows in Elmahmoudi2012.csv.
  File name: the first author is Elmahmoudi, not Elhawary as in the roadmap, so the file and the
  source column use Elmahmoudi2012.
  Table format: not per-patient. Tables 1 (inversions) and 2 (everything else) give one row per
  family, with a "Number of Patient" column and one mutation and one FVIII:C per family. Each
  family became one row per patient, repeating the family's variant and level: 7 inversion
  patients (families 8-12) plus 21 from Table 2 = 28. Severity comes out 19 severe / 5 moderate /
  4 mild, which are the paper's own totals.
  Left out: Table 2's Family 11 row (c.3637-3638insA, 2 patients). Family 11 is also the Table 1
  inversion family (type I, 2 patients); counting both gives 30 patients, but the paper says 28
  patients, 22 families and 19 severe. Dropping this row makes all of those, and "7 inversion
  patients in five families", agree. This is an inference: the paper does not say which entry is
  wrong. If the team wants them: 2 rows of c.3637dup (p.Ile1213Asnfs*28), <1%, Severe.
  Numbering: protein positions are printed as mature(precursor), e.g. p.G520(539)R; the precursor
  was used. For all 7 substitutions codon = ceil(c/3) equals the precursor position and the
  residue matches the F8 precursor. The protein position printed for c.3637 (1210) is 3 below
  what the cDNA gives (1213); the cDNA was followed.
  Notation fixes: c.6873-6876delTC has four positions for two bases and was read as
  c.6873_6874del. The Family 3 splice is printed only as "ag/GGC>ac/GGC" (intron 14, exon 15
  skipped); recorded as c.5220-1G>C. VariantValidator accepted c.5220-1G>C against NM_000132.3 with no reference-base warning.
  Family 6 is a 264 bp insertion printed c.4844ins264pb; kept as c.4844ins264, variant_type
  other (as NI-7: large insertions are not deletions), not validated. Family 4 (exons 1-13
  deleted) is large_deletion with hgvs_c blank. Family 8's atypical inversion pattern is recorded
  as inv22. Family 22's silent variant (p.Asn803Asn) is kept as synonymous because the paper
  reports it as causative. Family 21 (3 patients) is given as a range, 12-20.
  Conflict: Family 7 has FVIII:C 12.5% but is labelled Moderate (the paper counts it among its
  five moderate). Both are recorded as printed; clean_papers lets the level win, so it ends up
  mild (pipeline result 19 severe / 4 moderate / 5 mild).
  Indels: variant_type set to frameshift by hand; hgvs_c and hgvs_p taken from VariantValidator
  where it normalised them All 15 variants validated against NM_000132.3 (only the "newer transcript NM_000132.4 exists"
  warning, which the guide's transcript choice makes expected). 8 matched as written, including all 7
  substitutions with the same protein change and the splice. 5 indels were rewritten to
  VariantValidator's 3' form: c.90_91insA -> c.90dup (p.Leu31Thrfs*9; the paper prints X11),
  c.2236_2237insT -> c.2236dup, c.3870_3871insA -> c.3870dup, c.4379_4380insA -> c.4379dup,
  c.6873_6874del -> c.6876_6877del (p.Phe2294Serfs*90; the paper's p.2272(2291)TfsX is the same
  change at the 5' end). hgvs_p for the 7 indels comes from VariantValidator.

- PE-10 · 2026-12-30 · Mosaad et al. 2021 (Egypt, F8): 20 rows in Mosaad2021.csv (P1-P20).
  The paper tested 60 patients from 43 families and found a causative variant in 20, all severe,
  with no factor levels: P1-P6 Inv22 type 1, P7 Del22 type 1, P8-P9 Del22 type 2, P10 and P11
  exon-14 frameshifts, P12-P20 nonsense c.2440C>T p.Arg814*.
  P12-P20 are printed as one grouped row. The paper states the count (9) and the variant, so it
  is expanded to one row per patient, the same rule as the family rows in PE-9.
  Not extracted: 6 patients who carry only the natural variant c.3780C>G (p.Asp1260Glu), which is
  not causative, and the patients with no variant found.
  Del22 patterns are recorded as large_deletion with hgvs_c blank (an Int22h-mediated deletion has
  no cDNA description); Inv22 as inversion. Numbering: the paper numbers residues from
  NP_000123.1 with Met as 1, which is precursor, so no conversion was needed.
  VariantValidator: both frameshifts (c.2734_2735del, c.3091_3094del) validated against
  NM_000132.3 as written, with the same protein change; the only warnings were the newer-transcript
  and pending-LRG notices. c.2440C>T was checked locally (codon 814, CGA>TGA).
  For the limitations section: with PE-9 and PE-10, Africa has 66 records (severe 53, moderate 7,
  mild 6). 46 of them are null variants (nonsense 19, inversion 14, frameshift 9,
  large_deletion 4), which variant_rule predicts as severe, so it should score well on Africa.
  Only 13 records are mild or moderate, and 9 of those come from one cohort (Elmahmoudi).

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

- NI-2 · 2026-12-28 · Atik 2020 (Turkey) is extracted from Table 1 only: 42 rows out of 270 patients.
  The paper gives severity per variant only for the 36 novel variants (Table 1). The Appendix
  lists all 106 variants and their family counts, but no severity, and the text gives severity
  only as totals (221 severe, 49 moderate or mild). The extraction guide says severity is "as
  written in the paper", so rows without a stated severity were not included.
  Left out (228 patients): 106 Inv22 and 4 Inv1 (severity not stated per patient), 10 suspected
  large deletions (not confirmed), 13 with no mutation found, 95 sequence-variant families that
  appear only in the Appendix.
  - Decision (reviewer, 2026-12-28): do not add the 110 inversion patients. Three reasons:
  (1) cross-validation groups by hgvs_c and all 106 Inv22 patients share one value so 110 rows
  would add 2 groups which is weight and not information
  (2) West Asia already meets the RA-7
  threshold at 42 rows with all three severity classes
  (3) variant_rule predicts null -> severe,
  so a West Asia set dominated by one inversion would score near-perfectly under leave-one-region-out
  and say nothing about generalisation. This is also consistent with RA-5 which excluded the
  Zahari 2018 inversions.
  For the limitations section: Table 1 covers the novel variants only so our 42 rows are 71%
  severe while the full cohort is 221/270 = 82% severe. West Asia is a leave-one-region-out test
  region so this should be stated.
  The 42 rows rest on Turkey being in West Asia in region_map.csv (see PE-3).
  - Notation fixes: c. prefix added to 2936G>A, p. dot added to pG469E, c.7013del protein change
  taken from VariantValidator (p.L2338Rfs*57, the paper prints *42).

- NI-8 · 2026-12-30 · Extracted 11 Hemophilia B patient records from El-Kamah et al. 2021. The cohort includes 8 severe, 2 moderate and 1 mild patient. The reported c.880C>T variant is present across all eight severe patients from families 4, 5 and 6. These patients are related and therefore are not independent observations. Grouping by hgvs_c keeps the recurrent variant in one CV fold preventing variant-level leakage but the concentration of severe cases in a related group should be noted as a limitation when interpreting regional results.
  - The c.1150C>T / p.Arg384* variant is reported in the paper but could not be used in the extraction so the CSV contains 11 records rather than the 12 rows reported in the paper. Carrier mother-7 was excluded because no severity was reported for her.

- NI-9 · 2026-12-30 · Extracted 7 patient-level records from Abdi et al. 2014 (Algeria, Hemophilia A). Severity was assigned using the reported per-patient factor level with <1 parsed as 0.5 by parse_factor_level. Six of the seven extracted patients are severe. The five substitutions were checked against the genetic code and their codon changes verified. The inversion row with blank hgvs_p is retained under the existing inversion exemption. clean_papers reports 0 problems.
- The paper's table continues beyond HA16 but only 7 records were extracted. The remaining patients were not included because it is unclear whether they had no mutation identified or whether individual results were not reported. This requires clarification and should not be interpreted as confirmed absence of mutations.
- Africa currently has 18 records below the 30-record threshold for leave-one-region-out (LORO) evaluation. This region becomes eligible once the planned Tunisia and Mosaad extractions are added.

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