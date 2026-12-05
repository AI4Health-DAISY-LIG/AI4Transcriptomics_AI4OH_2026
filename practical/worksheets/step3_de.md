# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` from step 2: raw integer counts, 19,258 genes x 43 samples, genes with >= 10 counts in >= 9 samples; samples joined to GEO by `title`.
Design formula: two designs, both run (`results/step3_de/no_batch/` and `with_batch/`): `~ condition` and `~ batch + condition` for FSHD vs Control; `~ group` and `~ batch + group` for each authors' group (G1 to G4) vs Control. One model per factor, fitted on all 43 samples.
Covariates included and why, or why not: batch, in the second design, because it is unbalanced (batches I and II hold no control) and PC1 differs by batch (step 2). It is also partly confounded with the groups (batch I is mostly group 4), so adjusting for it may also remove true signal; hence both designs are reported.
Covariates you wanted and could not include, and why: sex and age (missing for all 9 controls on GEO); recruitment site (all controls are from Rochester, so site is fully confounded with being a control); muscle type (not on GEO; all controls are quadriceps); relatedness of controls to patients (not on GEO).
Number of samples per group: Control 9, FSHD 34 (G1 10, G2 5, G3 13, G4 6).

## Results

Design `~ condition` / `~ group` (no batch), padj < 0.05 (`no_batch/summary.txt`):

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 6,558 | 4,656 | 1,902 |
| Group 1 vs Control | 19,258 | 3,146 | 2,772 | 374 |
| Group 2 vs Control | 19,258 | 366 | 330 | 36 |
| Group 3 vs Control | 19,258 | 3,808 | 2,929 | 879 |
| Group 4 vs Control | 19,258 | 9,615 | 5,231 | 4,384 |

Design `~ batch + condition` / `~ batch + group`, padj < 0.05 (`with_batch/summary.txt`):

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 3,543 | 2,829 | 714 |
| Group 1 vs Control | 19,258 | 786 | 736 | 50 |
| Group 2 vs Control | 19,258 | 209 | 194 | 15 |
| Group 3 vs Control | 19,258 | 1,888 | 1,509 | 379 |
| Group 4 vs Control | 19,258 | 6,106 | 3,657 | 2,449 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/no_batch/` and `with_batch/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change: FSHD vs Control, design `~ condition` (`top_genes.txt`): COMP (+7.04), PLA2G2A (+7.04), CDKN1A (+3.65), PRG4 (+5.27), EPB41L3 (+1.90), MYL4 (+5.05), TNMD (+5.28), TNC (+3.78), SPP1 (+6.32), CCL13 (+4.85); all padj < 1e-4. Mostly extracellular matrix (COMP, PRG4, TNC, TNMD, SPP1), inflammation (PLA2G2A, CCL13) and regeneration (MYL4, embryonic/perinatal myosin light chain), consistent with the paper's GSEA.

The four biomarkers (`top_genes.txt`, no batch): up in FSHD vs Control (log2FC 6.3 to 7.6, padj <= 0.001), strongly up in G3 (5.2 to 7.2) and G4 (8.5 to 9.5), partly in G2 (only KHDC1L significant), not different in G1 (padj > 0.67).

## Checks

- Describe the p-value histogram: a high spike near 0 (about 45 % of p < 0.05 for FSHD vs Control, 32 % for G1), then a slowly decreasing tail rather than a flat one. Strong true signal, but the slow decay also suggests heterogeneity the model does not capture (site, muscle type, outlier biopsies). The G2 histogram (5 samples) has the smallest spike. Adding batch flattens the tail a little.
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only. (`overlap.csv`) FSHD vs Control: 3,498 in both, 3,060 without batch only, 45 with batch only. G1: 776 both, 2,370 / 10. G2: 179 both, 187 / 30. G3: 1,859 both, 1,949 / 29. G4: 5,912 both, 3,703 / 194. Adding batch removes about half of the genes (three quarters for G1) and adds very few: a large share of the unadjusted signal is shared with batch. Because batch is itself confounded with the groups, part of what it removes may be biology; I cannot separate the two with these data.
- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease. 3,146 genes without batch, 786 with batch. Explanations other than the disease: (1) the two outliers 01-0037 and 32-0016 are in group 1 and carry a strong extracellular matrix, immune and fat signature (step 2, Table S3); (2) site: 5 of 10 group 1 biopsies come from Seattle, all controls from Rochester; (3) muscle type: controls are all quadriceps, group 1 biopsies are mostly gastrocnemius (4) and tibialis anterior (5); (4) age (controls mean 35, FSHD 54) and sex balance differ; (5) batch: 2 group 1 biopsies are in batch II, which has no control; (6) relatedness and recruitment of controls (relatives from one biobank). An explanation within the disease is also possible: early pathology without detectable DUX4 target expression.
- The groups are built from the four DUX4 target genes (authors' `rnaseq.rank`). Testing those genes between a group and the controls is circular: G4 shows them as hugely up and G1 as unchanged by construction, so these tests cannot be used as evidence that the biomarkers discriminate.

## Decisions I made

- Run and report both designs; I do not pick one silently. The no-batch design is the closer reproduction of the paper (compared in step 4); genes found in both designs are my robust set.
- Significance at padj < 0.05 (Benjamini-Hochberg) with no fold-change threshold in this step; the authors' threshold (padj < 0.05 and |log2FC| >= 2) appears only in the sheet names of Tables S4 to S10 and is applied in step 4 to compare with them.
- One model on all 43 samples for the group factor (shared dispersion estimates). The paper's tables suggest one fit per group with its controls (each table lists only that group and the controls); not stated in the text.
- Groups taken as deposited (`rnaseq.rank`); I do not rebuild the clustering.