# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
|Low-expression genes | At least 10 counts in at least 9 samples | Remove low-expression genes while keeping all four biomarkers | 43 samples, 27506 genes | 43 samples, 19258 genes |

I tested three thresholds:
- 5 counts: 21606 genes kept
- 10 counts: 19258 genes kept
- 20 counts: 17255 genes kept

I chose 10 because it removes about 30% of the genes while keeping all four biomarkers. With a threshold of 20, LEUTX is removed.

I chose 9 samples because the smallest group contains 9 controls.

Does the paper state its thresholds? Quote them if it does, say so if it does not.
- I did not find an explicit threshold for filtering low-expression genes before PCA in the paper

Do the four biomarker genes of the paper pass your filter? 
 
 - Yes, all four biomarkers pass my filter.

| Biomarker | Samples with at least 10 counts | Result |
|-----------|--------------------------------|--------|
| LEUTX     | 10 | Kept |
| KHDC1L    | 20 | Kept |
| PRAMEF2   | 17 | Kept |
| TRIM43    | 14 | Kept |

The screenshot below shows the results obtained
with the three filtering thresholds.
![Filtering results](../results/step2_qc/filtering_result.png)

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition:
  [Condition](../results/step2_qc/pca_by_condition.png)

- PCA coloured by each technical variable:
  [Batch](../results/step2_qc/pca_by_batch.png),
  [Instrument](../results/step2_qc/pca_by_instrument_model.png),
  [Tissue](../results/step2_qc/pca_by_tissue.png)

- PCA coloured by the authors' group (`rnaseq.rank`):
  [RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)


Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

- PC1 explains 63,86% of the variance.
The controls are grouped together, while FSHD samples are more spread out.
The batch may also play a role because batches I and II only contain FSHD samples.

PC2 explains 11,17% of the variance.
Group 4 is clearly separated from the controls.

For age and gender, I do not see a clear separation.
Some values are missing.
All samples have the same tissue type and instrument model.


Compare your PCA with Figure 3 of the paper. The same or not, and why:

- When I compare my PCA with Figure 3 of the paper, I notice some similarities but also some differences.

In both graphs, the controls are grouped together and group 4 is far from the controls. I also found the same two outliers (01-0037 and 32-0016).

However, the explained variance is different

| PCA | PC1 | PC2 |
|-----|-----|-----|
| Paper | 38% | 14% |
| My results | 63,86% | 11,17% |

I also noticed that PC2 seems to be inverted compared to the paper. This is not a problem because the sign of a principal component can change without changing the PCA structure.

I think the differences could come from the filtering method the normalization or the number of genes used for the PCA.

Overall, I obtained a similar structure to the paper,even if I did not obtain exactly the same results.

## Samples I excluded, and why

- I did not exclude any samples.
Library sizes range from approximately 17,6 to 80,2 million count.
I did not find enough evidence to remove any sample.
I kept the two outliers because they are also identified in the original paper.

## Decisions I made

- I used `title` instead of `sample_id` because it matches all 43 samples.
- I kept all 43 samples.
- I tested three filtering thresholds: 5, 10 and 20.
- I chose 10 counts in at least 9 samples.
- I checked that all four biomarkers pass the filter.
- I used log2 CPM before PCA to reduce the effect of differences in library sizes.
- I decided to keep 2000 genes for PCA.
- I kept the two outliers.
- I identified a possible confounding effect between batch and condition which      should be considered in Step 3.
- I tested PCA with 1000, 2000 and 5000 genes.
  The explained variance changes slightly but the three plots remain very similar.
  I decided to keep 2000 genes. 
