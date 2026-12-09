# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Gene expression filter | At least 10 raw counts in at least 9 samples | I used 9 because the control group has 9 samples. This removes genes with very low counts across most of the dataset. | 43 samples and 27,506 genes | 43 samples and 19,258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.
No, the paper state its thresholds.

Do the four biomarker genes of the paper pass your filter? 
Yes, the four biomarker genes of the paper pass your filter.


## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: `results/step2_qc/pca_by_condition.png`
- PCA coloured by each technical variable: `results/step2_qc/pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`
- PCA coloured by the authors' group (`rnaseq.rank`): `results/step2_qc/pca_by_rnaseq_rank.png`

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

Compare your PCA with Figure 3 of the paper. The same or not, and why:

## Samples I excluded, and why

-

## Decisions I made

-
