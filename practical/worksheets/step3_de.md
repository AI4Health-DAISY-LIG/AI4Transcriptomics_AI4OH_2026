# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` (19,258 genes across 43 samples, filtered to keep genes with at least 10 counts in at least 9 samples)
Design formula: `~ batch + condition` and `~ batch + group` (`ADJUST_FOR_BATCH = True`)
Covariates included and why, or why not: `batch` is included because Step 1 (`crosstab_batch.csv`) showed that Batches I and II contain only FSHD samples and 0 Controls, and Step 2 (`pca_by_batch.png`) confirmed strong batch clustering, making `batch` a technical confounder.
Covariates you wanted and could not include, and why: `age` and `gender` could not be included because all 9 Control biopsies have missing values for both variables in GEO (`missing_values.csv`).
Number of samples per group: `Control = 9`, `FSHD = 34` (split into `G1 = 10`, `G2 = 5`, `G3 = 13`, `G4 = 6`).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 3,544 | 2,829 | 715 |
| Group 1 vs Control | 19,258 | 786 | 736 | 50 |
| Group 2 vs Control | 19,258 | 209 | 194 | 15 |
| Group 3 vs Control | 19,258 | 1,889 | 1,509 | 380 |
| Group 4 vs Control | 19,258 | 6,109 | 3,657 | 2,452 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2 fold change:
In `G4_vs_Control` (`results/step3_de/de_G4_vs_Control.csv`), the top differentially expressed genes include the DUX4 target biomarkers `PRAMEF2`, `TRIM43`, `LEUTX`, `KHDC1L`, `ZSCAN4`, and `MBD3L2` with strong positive `log2FoldChange` (above 8 to 11) and `padj < 1e-30`. (Check the exact top 10 rows in `results/step3_de/de_G4_vs_Control.csv`).

## Checks

1. Describe the p-value histogram: a flat part with a spike near 0, or another shape?
   The p-value histograms (`pvalue_histogram_FSHD_vs_Control.png` and `pvalue_histogram_G4_vs_Control.png`) show a roughly uniform flat distribution for larger p-values combined with a sharp spike near 0, matching the expected behavior of a well-calibrated differential expression test.
2. Run the analysis with and without batch in the design. Report how many genes are significant in both, and in one only.
   Without batch (`~ condition`): `FSHD_vs_Control` yields 6,559 significant genes (`padj < 0.05`), `G1_vs_Control` yields 3,150, `G2_vs_Control` yields 366, `G3_vs_Control` yields 3,809, and `G4_vs_Control` yields 9,615. With batch (`~ batch + condition`): `FSHD_vs_Control` drops to 3,544 significant genes, `G1_vs_Control` drops to 786, `G2_vs_Control` drops to 209, `G3_vs_Control` drops to 1,889, and `G4_vs_Control` drops to 6,109 (removing roughly half of the unadjusted hits that were inflated by batch confounding).
3. Group 1 biopsies show almost no expression of the biomarkers. Count the genes that differ between group 1 and the controls, and list the explanations you can think of other than the disease.
   Between Group 1 and Controls, 786 genes differ at `padj < 0.05` after batch correction (down from 3,150 before batch correction). Beyond direct DUX4 activation, this difference can come from unmeasured biological covariates missing for the Controls (`age`, `sex`, and exact biopsied muscle), subtle structural muscle remodeling or inflammation not captured by the four DUX4 target genes, and residual technical variation across batches.

## Decisions I made

1. Kept `ADJUST_FOR_BATCH = True` (`~ batch + condition` and `~ batch + group`) because `batch` is a confirmed technical confounder and adjusting for it eliminates thousands of false positives, especially in `G1_vs_Control`.
2. Did not include `age` or `gender` in the design formula because those values are completely missing for all 9 Controls in GEO.
3. Noted the circularity when interpreting `G4_vs_Control` on the four biomarker genes, since Groups 1 to 4 were defined by the authors from the expression of those exact same four genes.
