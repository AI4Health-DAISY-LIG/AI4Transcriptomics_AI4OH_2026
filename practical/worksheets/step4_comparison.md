# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: transform the counts with DESeq2 rlog, take the four biomarkers (LEUTX, KHDC1L, PRAMEF2, TRIM43), subtract from each sample the average of the 9 controls for each gene, and add the four differences. Methods, RNA-Seq analysis: "The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."
What you could not apply as stated, and the substitute you chose: rlog does not exist in PyDESeq2. I used PyDESeq2's VST (variance stabilizing transformation, `dds.vst(use_design=False)`), the other DESeq2 transformation of the same family, fitted blind to the design on all genes with at least one read (`biomarker_score()` in `scripts/step4_compare_with_paper.py`). The scale differs from rlog (my scores are larger), but the ranking is almost identical.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | paper: 10, 5, 13, 6; GEO rnaseq.rank: 10, 5, 13, 6 | I use the deposited groups; my score separates them without overlap (G1 max 1.08 < G2 min 1.40, G2 max 3.23 < G3 min 5.82, G3 max 13.82 < G4 min 16.51) | yes |
| My score against the deposited score (Spearman) | GEO rnaseq.score | rs = 0.996, n = 34 (`score_correlations.csv`) | yes |
| Biomarker expression in the controls | paper: zero reads for most biomarkers, all < 0.1 RPKM | my control scores -0.32 to 1.19, overlapping group 1 (-0.32 to 1.08); at most 3 counts per biomarker (step 2) | yes |
| STIR-positive biopsies that express DUX4 targets | paper: 20 of 23 (87 %, groups 2 to 4) | GEO stir > 0: 23 biopsies, 20 in groups 2 to 4 | yes |
| Mean score in MRI-normal and in STIR-positive muscles | paper: 1.4 (SD 2.4) MRI-normal vs 7.7 (SD 5.7) STIR+ | MRI-normal = STIR 0 and T1 0 (n = 10), STIR+ = STIR > 0 (n = 23). Deposited score: 1.4 (SD 2.6) vs 7.7 (SD 5.9); my score: 1.7 (SD 3.5) vs 10.0 (SD 7.1), Mann-Whitney P = 0.0007 (`results/step5_reproducibility/mri_comparison.csv`) | yes. The biopsy with STIR 0 that is not MRI-normal is 01-0022-1 (T1 = 3); my VST scale is larger |
| Score against STIR rating (Spearman) | paper: rs = 0.61, P < 0.001 | rs = 0.577, n = 34 | close |
| Score against pathology score (Spearman) | paper: rs = 0.63, P < 0.001 | rs = 0.571, n = 32 | close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
The Results text gives 12 Spearman correlations with a p-value (MRI vs pathology, pathology vs RNA, T1, fat fraction and STIR vs RNA score and rank), and Supplementary Figure 7 gives the full set. The paper never mentions a correction for multiple testing (no Bonferroni, FDR or adjusted p-value in the text).

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

The paper compares each FSHD group with the controls with DESeq2 (R 3.4, Bioconductor 3.5, DESeq2 version not given), then runs GSEA (GOSeq). The DE gene lists are in Supplementary Tables S4 to S10; the main text names genes only in Figures 1, 4 and 5 and states no padj or fold-change threshold. My claims are in `paper/paper_claims.csv` and the joins in `results/step4_comparison/claims_vs_results_*.csv`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD + 9 controls; Table S4 uses only the 2 outlier group 1 samples vs controls | 43 samples, groups 10/5/13/6 + 9 controls | yes, except Table S4 which I cannot redo with my contrasts |
| Filtering | not stated; authors' GitHub code: more than 20 counts in total | >= 10 counts in >= 9 samples, 19 258 genes | different rule |
| DE method and version | DESeq2, R 3.4 / Bioconductor 3.5 | PyDESeq2 0.5.4 | same method, different implementation |
| Design and covariates | not stated; authors' GitHub code: `~ pheno_type`, no batch, padj < 0.05 and abs(log2FC) >= 2 | `~ batch + group` | different design; with the authors' rule I find 302 genes in group 2, a comment in their code says 306 (`step5_reproducibility.md`) |
| DUX4 target genes that differ in group 3 | 47 of 54 candidate genes; the 4 biomarkers up | the 4 biomarkers up, padj < 0.001 (log2FC 4.7 to 7.2); the 54-gene list is in a supplementary table I did not test | yes for the 4 biomarkers (circular) |
| DUX4 target genes that differ in group 4 | 54 of 54; the 4 biomarkers up | the 4 biomarkers up, padj < 1e-7 (log2FC 8.0 to 9.5) | yes for the 4 biomarkers (circular) |
| Other genes the paper highlights, and their direction | Fig 4 (C1QA, C1QB, C2, C3, C7, CCL18, CD44, CTLA4, TIMP1) and Fig 5 (CDKN1A, CIDEC, COL1A1, COL1A2, COL3A1, COMP, PLA2G2A, SAA1, SFRP2): up in the 2 outliers and progressively up in groups 2 to 4; MYF5 and MYOD1 down in the outliers (Table S4) | all 18 Fig 4/5 genes up and significant in FSHD vs Control and in group 4; 13 of 18 in group 1, 4 of 18 in group 2 (n = 5), 15 of 18 in group 3; fold change largest in group 4 for most. MYF5 and MYOD1 not significant in group 1 (all 10 samples) | yes for direction; the progression is clear in group 4, weaker in groups 2 and 3 |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
- not stated anywhere, decided by me (say what you chose);
- stated and matching, but I could not apply it (say why).

Stated in the paper but not matching the deposited data:
- GEO accession: the paper says the data were "deposited to GEO series GSExxxxx"; the real accession is GSE115650 (`fair_score.md`, F3).
- Sample 01-0022: the counts column is 01-0022-1, the GEO sample_id is 01-0022; same GEO record GSM3186680, and the authors' code keeps the "-1" library (Issue #22). I joined on title (`step1_audit.md`).

Not stated in the paper, decided by me (the authors' GitHub code gives its own values, see `paper/analysis_parameters.csv`):
- Gene filter: >= 10 counts in >= 9 samples (`step2_qc.md`).
- PCA input: log2 CPM of the 2000 most variable genes (`step2_qc.md`).
- DE design: `~ batch + group`, batch included because it is a confounder (`step3_de.md`).
- DE threshold: padj < 0.05, no fold-change cut (the paper gives none for Tables S4 to S10).
- DESeq2 version: only R 3.4 and Bioconductor 3.5 are given.

Stated and matching, but I could not apply it:
- rlog: PyDESeq2 has no rlog; I used VST. My score still correlates at rs = 0.996 with the deposited score.
- Muscle biopsied and genotype per subject: in Supplementary Table S1, not in GEO, so I could not use them as covariates.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- Muscle biopsied: controls all quadriceps, FSHD only 6 of 34 quadriceps. Not adjustable: not recorded per sample in GEO.
- Batch: controls only in batches III and IV. Adjustable: batch is in GEO and in my design.
- Age: controls mean 35 years, FSHD mean 54. Not adjustable: missing for all controls in GEO.
- Sex: controls 6 F / 3 M, FSHD 12 F / 22 M. Not adjustable: missing for all controls in GEO.
- Recruitment site: controls from Rochester only, FSHD from Rochester and Seattle. Not adjustable: site not in GEO.
- Family relation: controls are spouses, parents or siblings of patients. Not adjustable: no link between samples in GEO.

Then take one conclusion of the paper and say how far your analysis supports it.

Conclusion: extracellular matrix, immune and inflammatory genes are elevated in FSHD muscle with mild pathology and very low or undetectable DUX4 target expression (group 1).
My analysis supports it only partly. In group 1 vs Control, 786 genes differ (`~ batch + group`) and 13 of the 18 genes of Figures 4 and 5 are significantly up, while the four biomarkers do not differ. But fitting group 1 and the controls alone, 2 046 genes differ with the two outliers 01-0037 and 32-0016 and only 264 without them (`step3_de.md`): most of the group 1 signal comes from 2 of 10 biopsies. And the controls are all quadriceps while group 1 is mostly gastrocnemius and tibialis anterior, which the authors themselves say "might reflect differences in the type of muscle". So the data show the signal in some group 1 biopsies, not in group 1 as a whole, and cannot separate it from muscle type.

## What I would ask the authors

Three questions at most.

1. Could you deposit the muscle biopsied for each sample on GEO, and why were all controls taken from the quadriceps? Without it, muscle type cannot be separated from disease.
2. Which gene filter and which DESeq2 design (with or without batch) produced Supplementary Tables S4 to S10? Adding batch halves my number of significant genes.
3. Were the p-values of the Spearman correlations corrected for multiple testing? The Results report 12 of them, plus the set in Supplementary Figure 7.

## Choices I made and would defend

- Join on `title` and keep all 43 samples: same GEO record and same choice as the authors' code (`step1_audit.md`, Issue #22).
- Keep the outliers 01-0037 and 32-0016: no technical failure, kept by the authors; I report how much they drive group 1 instead of removing them (`step2_qc.md`, `step3_de.md`).
- Include batch in the design: batch is a confounder (`step1_audit.md`); the result is more conservative and almost a subset of the no-batch result (`step3_de.md`).
- VST instead of rlog for the score: same family of DESeq2 transformations, rs = 0.996 with the deposited score.
- Treat the biomarker results in groups 3 and 4 as circular: the groups were built from these genes, so they are not independent evidence.
