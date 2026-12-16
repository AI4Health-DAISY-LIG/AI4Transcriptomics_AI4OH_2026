# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Sample join on `title` | Exact match on GEO `title` (`43/43` matched) with a strict `ValueError` check | Joining on `char:sample_id` drops biopsy `01-0022-1` (recorded as `01-0022` in GEO) | 43 samples, 27,506 genes | 43 samples, 27,506 genes |
| Low-count gene filter | `>= 10` counts in `>= 9` samples (`min_samples` = size of Control group) | Removes unexpressed genes and noise while keeping genes expressed in at least one full condition group | 43 samples, 27,506 genes | 43 samples, 19,258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.
The paper does not state its exact low-count gene filtering threshold in the Methods section.

Do the four biomarker genes of the paper pass your filter?
Yes, all four DUX4 target biomarkers (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`) pass the filter (`True` for all four genes).

## Exploration

Figures (in `results/step2_qc/`):

1. PCA coloured by condition (`pca_by_condition.png`): Control samples group tightly on one side of PC1, while FSHD samples spread widely along PC1, with active FSHD samples separating clearly from Controls.
2. PCA coloured by each technical variable (`pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`): `pca_by_batch.png` shows visible clustering by sequencing batch (Batches I and II contain only FSHD samples, whereas Batches III and IV contain both FSHD and Controls), while `instrument_model` and `tissue` are constant across all 43 biopsies.
3. PCA coloured by the authors' group (`pca_by_char_rnaseq_rank.png` and `pca_by_char_rnaseq_score.png`): Samples arrange progressively along PC1 from Group 0 (Controls) and Group 1 toward Group 4 (highest DUX4 target expression).

Name the variable that separates the samples on PC1, then on PC2: the condition, a technical variable, the authors' group, or none you can name. Give the variance PC1 and PC2 explain.
On PC1, the authors' DUX4 RNA-seq group and score (`rnaseq.rank` / `rnaseq.score`) and condition separate the biopsies. On PC2, the technical variable `batch` (along with residual inter-individual variation) contributes to sample separation. PC1 explains about 17% of the variance and PC2 explains about 12% of the variance (exact values in `results/step2_qc/pca_variance.csv`).

Compare your PCA with Figure 3 of the paper. The same or not, and why:
The overall pattern is consistent with Figure 3 of Wang et al. (2019). Control and mild Group 1 FSHD biopsies cluster close together, whereas Group 3 and Group 4 FSHD biopsies separate clearly along the primary axis of variation driven by DUX4 target gene activation. Minor differences in exact percentages and orientation come from using the top 2,000 most variable genes on `log2(CPM + 1)` rather than the exact `rlog`-transformed gene set used by the authors.

## Samples I excluded, and why

1. None. All 43 biopsies (34 FSHD and 9 Control) were kept after verifying library sizes (`library_sizes.png`), which showed comparable sequencing depths across all samples and no extreme outlier.

## Decisions I made

1. Joined `sample_table.csv` and the raw count matrix on `title` instead of `char:sample_id` and added a `ValueError` check in `load_counts()` so biopsy `01-0022-1` is not dropped.
2. Kept the low-count filter of at least 10 counts in at least 9 samples (19,258 genes kept) after verifying that all four DUX4 biomarkers survive.
3. Retained all 43 samples for PCA and differential expression analysis.