# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: for each biopsy, the rlog expression of the four DUX4 target biomarkers (LEUTX, KHDC1L, PRAMEF2, TRIM43) is taken relative to the mean of the controls, and the four differences are summed. Biopsies are then ranked into groups 1 to 4 by this score. I rely on the Methods paragraph on the RNA-seq biomarker score (R 3.4, Bioconductor 3.5).
What you could not apply as stated, and the substitute you chose: I did not run DESeq2's rlog in R. I used log2(DESeq2-normalised count + 1), computed with `pydeseq2.preprocessing.deseq2_norm`, and kept the paper's sum of differences to the control mean (`biomarker_score` in `scripts/step4_compare_with_paper.py`).

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6 (GEO `rnaseq.rank`) | 10, 5, 13, 6 (I reuse the deposited groups) | Yes, by construction |
| My score against the deposited score (Spearman) | deposited `rnaseq.score` | 0.995 (n = 34); 0.955 with `rnaseq.rank` | Yes |
| Biomarker expression in the controls | not detected or < 0.1 RPKM | 0 of 9 controls with >= 10 counts for any biomarker (step 2); my score in controls: median -0.51, max 1.90 | Yes |
| STIR-positive biopsies that express DUX4 targets | 20 of 23 (the pathology section says 22 STIR+) | 20 of 23 (groups 2 to 4) | Yes, but the paper is inconsistent (22 vs 23) |
| Mean score in MRI-normal and in STIR-positive muscles | higher in STIR+; deposited score: 1.38 (SD 2.58) vs 7.67 (SD 5.85), Mann-Whitney p = 0.0012 | mine: 2.86 (SD 5.75) vs 15.41 (SD 9.81), p = 0.0007; 10 MRI-normal (STIR 0 and T1 0) | Yes in direction; my scale differs (log2 normalised counts, not rlog) |
| Score against STIR rating (Spearman) | 0.61 | 0.573 (n = 34) | Close |
| Score against pathology score (Spearman) | 0.63 | 0.574 (n = 32) | Close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

The text reports 12 correlations with a p-value (T1-DIXON, T1-pathology, FF-pathology, FF in the T1 = 0 subgroup, STIR-pathology, pathology-RNA, and T1, FF and STIR each against the score and the rank). No correction for multiple testing is mentioned. With 12 tests, a Bonferroni threshold would be 0.05 / 12 = 0.004. The FF-subgroup correlation (p = 0.14) is not significant even before correction.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

The paper tests each group (1 to 4) against the controls, plus the two group 1 outliers against the controls (Table S4), with DESeq2 in R 3.4 / Bioconductor 3.5. The thresholds (padj < 0.05, |log2FC| >= 2) appear only in the names of the supplementary sheets. Highlighted genes: the DUX4 targets, then immune and complement genes (Fig. 4) and extracellular matrix genes (Fig. 5), progressively higher from group 2 to group 4.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD in 4 groups, 9 controls; each group fitted with the controls only | 43 count columns (34 FSHD including the second library 01-0022-1, 9 controls), all in one model | Partly: my model shares dispersion across all groups |
| Filtering | not stated | >= 10 counts in >= 9 samples: 19258 of 27506 genes | Not stated: my choice |
| DE method and version | DESeq2, version not given (R 3.4, Bioconductor 3.5) | PyDESeq2 0.5.4 | Same model, different implementation |
| Design and covariates | `~ group` per comparison, no covariate stated | `~ group` and `~ batch + group` | Yes without batch |
| DUX4 target genes that differ in group 3 | 47 of 54 | 34 of the 34 that I could test (20 of the 54 not in my filtered table) | Yes for those tested; circular (groups built from DUX4 targets) |
| DUX4 target genes that differ in group 4 | 54 of 54 | 34 of 34 tested | Yes for those tested; circular |
| Other genes the paper highlights, and their direction | 22 genes up in group 4 (Fig. 4 and 5: C1QA ... TIMP1, CDKN1A ... SFRP2); MYF5 and MYOD1 down in the 2 group 1 outliers | all 22 significant and up in G4, with and without batch; MYF5 and MYOD1 not significant in my G1 (10 biopsies) | Yes; MYF5/MYOD1 not comparable (different samples) |

Overlap with the authors' tables (`results/step4_comparison/paper_tables_overlap.csv`, padj < 0.05 and |log2FC| >= 2, no batch): G1 334 of 393 paper genes (0.97 of those I tested), G2 164 of 303 (0.56), G3 601 of 816 (0.97), G4 1829 of 2826 (0.97). Direction agrees for 100 % of shared genes. Most paper genes I miss were removed by my filter. With batch, the overlap falls to 0.37 to 0.79.

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
  - the number of STIR+ biopsies: 22 in the pathology section, 23 in the RNA section; GEO gives 23;
  - the accession number is written "GSExxxxx" in the paper.
- not stated anywhere, decided by me (say what you chose);
  - gene filter: >= 10 counts in >= 9 samples;
  - how to handle the second library 01-0022-1: kept, joined on GEO `title` (issue #22);
  - whether to adjust for batch: I ran both designs;
  - the |log2FC| >= 2 threshold, found only in the sheet names: applied when comparing with the tables.
- stated and matching, but I could not apply it (say why).
  - rlog for the score: R and DESeq2 are not in the course environment; replaced by log2 normalised counts (Spearman 0.995 with the deposited score);
  - DESeq2 in R 3.4: replaced by PyDESeq2 0.5.4;
  - one model per group with its controls: I fitted one model with all groups, so dispersion estimates differ.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- Recruitment site: all controls come from Rochester, FSHD from Rochester and Seattle. Site is readable from the id prefix, but Seattle FSHD have no matching control, so site and disease cannot be fully separated.
- Sequencing batch: batches I and II hold no control; batch I is mostly group 4. Adjustable (`char:batch`), but adjusting removes about half of the signal, because batch is confounded with group.
- Muscle: all controls are quadriceps; FSHD are mostly gastrocnemius and tibialis anterior (only 6 quadriceps) (paper, Table S1). Not in GEO (`tissue` is "muscle biopsy" for all 43), so not adjustable with the deposited data.
- MRI selection: FSHD muscles were chosen by MRI (many STIR+); the controls come from a biobank and have no MRI values in GEO. Not adjustable.
- Family relationship: the controls are unaffected relatives of patients. Not adjustable (no pedigree deposited).
- Age and sex: controls 6 F / 3 M, mean age 35 in the paper, but on GEO age and sex are missing for all 9 controls (`step1_audit.md`), so not adjustable.
- Library size and instrument: deposited or computable, adjustable; DESeq2 normalisation already handles library size.

Then take one conclusion of the paper and say how far your analysis supports it.

Conclusion: "DUX4 target expression is associated with active (STIR-positive) disease on MRI." My analysis supports it: with my own score, 20 of 23 STIR+ muscles express DUX4 targets, the score is higher in STIR+ than in MRI-normal muscles (p = 0.0007), and the Spearman with STIR is 0.57. Limits: 34 biopsies, one biopsy per muscle, a cross-sectional design, and 12 uncorrected correlations. It shows an association, not that DUX4 causes the MRI changes.

## What I would ask the authors

1. Is the number of STIR-positive biopsies 22 or 23, and which biopsy differs between the two sections?
2. Which gene filter did you apply before DESeq2, and were the 54 DUX4 candidate genes all tested? 20 of them are not in my table after a filter of 10 counts in 9 samples.
3. Which DESeq2 version and rlog settings (blind or not, fitted on all samples or per group) produced the deposited score, and is the code that made the tables the version on github.com/TapscottLab/FSHD-Biopsy-RNA-seq?

## Choices I made and would defend

- Log2 normalised counts instead of rlog for the score: it ranks biopsies almost exactly like the deposited score (Spearman 0.995).
- Report both designs, with and without batch: batch is confounded with group, so neither design alone is honest.
- Use the paper's own thresholds (padj < 0.05, |log2FC| >= 2) when comparing with its tables, and padj < 0.05 alone elsewhere.
- Keep the authors' groups even though they are circular, and flag every DUX4 target result as circular.
- Join on GEO `title`, keeping 01-0022-1 as the authors did (issue #22).