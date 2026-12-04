# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|gene expression|> = 10 counts in >= 9 samples|I chose 9 because it is the number of samples in the smallest group (controls). This removes genes with very low expression while keeping genes detected in at least 9 samples.|43 samples; 27 506 genes|43 samples; 19 258 genes|
| | | | | |

Does the paper state its thresholds? Quote them if it does, say so if it does not. 
The paper does not report a specific gene count thresholds. i therefore selected a threshold of at least 10 counts in at least 9 samples.
Do the four biomarker genes of the paper pass your filter? 
All four biomarker genes pass the filtering threshold (at least 10 counts in at least 9 samples):
-LEUTX: detected in 10 samples - PASS
-KHDC1L: detected in 20 samples - PASS
-PRAMEF2: detected in 17 samples - PASS
-TRIM43: detected in 14 samples - PASS

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: pca_by_condition.png
- PCA coloured by each technical variable: pca_by_batch.png, pca_by_instrument_model.png and pca_by_tissue.png 
- PCA coloured by the authors' group (`rnaseq.rank`): pca_by_rnaseq_rank.png

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.
PC1 explains 63.86% of the variance and PC2 11.17%. Together they explain 75.03% of the table variance.
The main separation along PC1 is related to the authors'RNA seq groups. Controls and FSHD samples with lower RNA seq ranks are mainly found on the left, while samples with higher ranks tend to be further to the right. This suggest that PC1 reflects differences in gene expression between the FSHD groups. the condition also contributes to this pattern, although some FSHD samples overlap with the control.
For PC2 there is no clear separation according to one specific variable. Samples from rank 4 tend to have higher PC2 values while samples 01-0037 and 32-0016 have very negative PC2 values and are separated from the other samples. Batch shows some differences in sample distribution, but it does not explain the overall pattern. Instrument model and tissue do not contribute to the separation because all samples have the same instrument model and tissue type.

Compare your PCA with Figure 3 of the paper. The same or not, and why:
My PCA shows a similar overall pattern to figure 3 of the paper. In both analyses, the control samples cluster together while the FSHD samples show more variation. Some mild FSHD samples overlap woth the controls whereas sampes from higher RNA seq groups end to be further along PC1. Both analyses also show that samples 01-0037 and 32-0016 are outliers.
However the percentage of variance explained is different. In my PCA, PC1 is 63.86% and PC2 11.17% compared with 38% and 14% in figure 3. 
These differences may be due to the filtering and analysis method. for example i used the 2000 most variable genes out of 19 258 retained after filtering. The paper may have used different gene selection or filtering or normalization settings. Overall my PCA shows a similar separation of the samples to figure 3 but the exact positions and variance explained are different.


## Samples I excluded, and why

-No samples were excluded. All 43 samples (34 FSHD and 9 controls) were matched successfully to the GEO metdata using the sample title
Samples 01-0037 and 32-0016 appear as outliers in the PCA but I kept them in the analysis. Their library sizes are relatively low compared with many other samples but other samples also have similarly low library sizes.  Therefore, the PCA position alone was not considered sufficient reason to exclude them.

## Decisions I made

-used the sample title to match the count matrix with GEO metadata giving 43 matched samples
-kept all 43 samples
- applied a gene filtering threshold of at least 10 counts in at least 9 samples
chose 9 samples because it corresponds to the size of the smallest group (controls)
checked the four biomarker genes against the filtering threshold
-used PCA to explore biological and technical sources of variation
kept the 2000 most variable genes for PCA
Kept samples 01-0037 and 32-0016 despite their outlier positions because there was no sufficient reason to exclude them.