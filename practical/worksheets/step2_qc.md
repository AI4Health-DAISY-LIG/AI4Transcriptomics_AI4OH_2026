# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low-count genes | >= 10 counts in >= 9 samples (9 = size of the smallest group, the controls) | keeps a gene expressed in at least a whole group, so genes expressed only in controls or only in some FSHD samples are kept | 43 samples, 27 506 genes | 43 samples, 19 258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.
No. The Methods describe read trimming, alignment and counting but give no gene filtering rule, and no detail on the PCA (input values, transformation, number of genes).
Do the four biomarker genes of the paper pass your filter? Yes, all four. Samples with >= 10 counts: LEUTX 10, TRIM43 14, PRAMEF2 17, KHDC1L 20. LEUTX passes only just (threshold 9). In the 9 controls the four genes have at most 3 counts.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: `results/step2_qc/pca_by_condition.png`
- PCA coloured by each technical variable: `results/step2_qc/pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`
- PCA coloured by the authors' group (`rnaseq.rank`): `results/step2_qc/pca_by_rnaseq_rank.png`

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

PCA on log2 CPM of the 2000 most variable genes (`pca_variance.csv`): PC1 64 %, PC2 11 %.
- PC1: the authors' group. Controls sit at the left, FSHD groups 1 to 4 move progressively to the right, group 4 at the far right. Genes with the largest PC1 loadings are muscle genes on the left (MYH1, MYH2, MYH7, CKM, TTN) and fat and fibrosis genes on the right (ADIPOQ, PLIN1, COL1A1, COMP), so PC1 reads as muscle replaced by fat and fibrous tissue, i.e. disease severity. Condition alone does not separate on PC1: several group 1 FSHD samples overlap the controls.
- PC2: none I can name cleanly. It opposes regeneration genes (MYH3, MYH8, CHRNA1) to fat genes; the two outliers 01-0037 and 32-0016 have the lowest PC2.
- Batch: batch I holds only group 3 and 4 samples, so on PC1 batch and severity cannot be told apart.
- Changing n_top (500, 2000, 5000, all 19 258 genes) does not change the picture: PC1 scores correlate at |r| >= 0.99 and the same two samples are the most extreme.

Compare your PCA with Figure 3 of the paper. The same or not, and why:
The same pattern. The paper reports controls clustered together, FSHD groups 1 to 4 progressively further away, and samples 01-0037 and 32-0016 (group 1) as outliers; my PCA shows all three. I cannot compare axes or variance because the paper does not say which values or genes its PCA used.

## Samples I excluded, and why

- None. All 43 samples are kept.
- 01-0037 and 32-0016 (FSHD group 1) are outliers on PC1 and PC2, but I keep them: their library sizes are low (32-0016: 20.0 M reads, 2nd lowest; 01-0037: 25.9 M, 4th lowest), but 32-0008 (17.6 M) and 32-0017 (24.2 M) are as low and are not outliers, so depth does not explain it and CPM corrects for it; the paper keeps them too (Figure 3) and describes them as enriched in extracellular matrix and inflammation genes, so they look like a real disease state, not a technical failure. 

## Decisions I made

- Join counts to samples on `title` (line 40 of `scripts/step2_qc_exploration.py`), as decided in step 1: 43 samples instead of 42.
- Keep the default gene filter (>= 10 counts in >= 9 samples): it keeps the four biomarker genes; the paper gives no rule to follow.
- Keep n_top = 2000 for the PCA: 500, 5000 or all genes give the same picture.
- Keep the two outliers 01-0037 and 32-0016 (see above).
