# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter :Gene expression filter



| Threshold I chose : At least 10 counts in at least 9 samples

| Why : To remove genes with very low expression while keeping genes expressed in at least the smallest condition group

| Samples and genes before: 43 samples, 27,506 genes 

| after: 43 samples, 19,258 genes 


Does the paper state its thresholds? Quote them if it does, say so if it does not.

The paper does not report a specific gene-level filtering threshold equivalent to the one used here (at least 10 counts in at least 9 samples). Therefore, I selected this threshold for this analysis and documented it in the code.

Do the four biomarker genes of the paper pass your filter? 
Yes. All four biomarker genes passed the filter:

LEUTX

KHDC1L

PRAMEF2

TRIM43



## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: pca_by_condition.png
- PCA coloured by each technical variable: pca_by_batch.png, pca_by_instrument_model.png

- PCA coloured by the authors' group (`rnaseq.rank`): pca_by_rnaseq_rank.png

Additional PCA plots are available for the other metadata variables.


Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

PC1 (63.86%): The strongest separation is associated with the technical variable batch.

PC2 (11.17%): The strongest separation is associated with the authors' group variable rnaseq.rank.

Together, PC1 and PC2 explain approximately 75.03% of the total variance.

The PCA also shows some separation between FSHD and Control samples, but the condition is not the only factor associated with the observed variation.




Compare your PCA with Figure 3 of the paper. The same or not, and why:

The PCA plots show some similarities, particularly the partial separation between FSHD and Control samples. However, they are not exactly the same.

One important reason is that the samples used in this analysis are baseline samples, whereas Figure 3 of the paper uses follow-up visit samples and controls. In addition, technical and sample-related variables, especially batch and rnaseq.rank, are associated with the variation observed in our PCA.

## Samples I excluded, and why

- No samples were excluded during the current filtering step. All 43 samples were retained.


## Decisions I made

I matched count columns to GEO metadata using title instead of char:sample_id, because all 43 samples matched by title, while one sample (01-0022-1) did not match by sample_id. This allowed us to retain all 43 samples without dropping any.

I selected a gene filtering threshold of at least 10 counts in at least 9 samples. This removed low-expression genes while retaining 19,258 genes for downstream analysis.

I retained all 43 samples because the metadata and count data could be matched successfully using the sample titles.

For PCA, I used the 2,000 most variable genes after filtering. This allowed the main sources of variation between samples to be explored.

I examined PCA plots using condition, technical variables, and the authors' rnaseq.rank grouping to distinguish biological variation from possible technical effects.
