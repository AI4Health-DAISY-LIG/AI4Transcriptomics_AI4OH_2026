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

PC1 (63.86%): The plot shows some association with batch, particularly among samples with extreme PC1 values. However, the batches are not clearly separated, so batch cannot be identified as the sole or definitive driver of PC1.

PC2 (11.17%): The authors' group variable, rnaseq.rank, shows a clearer association with PC2. Rank 4 samples tend to have higher PC2 values, while Rank 1 samples are generally located lower on the axis.

Together, PC1 and PC2 explain approximately 75.03% of the total variance. These observations are descriptive and do not establish causality.

The PCA shows partial separation between FSHD and Control samples, mainly along PC2. Control samples are mostly located in the lower-left region, while FSHD samples show greater dispersion. However, the two conditions are not completely separated, indicating that disease status is not the only source of variation.




Compare your PCA with Figure 3 of the paper. The same or not, and why:

The PCA results show some similarities to Figure 3 of the paper, particularly the clustering of control samples in the lower-left region and the greater dispersion of FSHD samples.

However, the results are not directly identical. The paper presents PCA based on total RNA-seq data and colours samples according to the four FSHD groups defined by DUX4 target gene expression, together with controls. In this analysis, PCA was performed using log2(CPM) values from the 2,000 most variable genes after filtering, and the main plot was coloured by disease condition.

When coloured by the authors' rnaseq.rank variable, the samples show an association between group rank and PC2, although the groups are not completely separated.

Differences in the PCA approach, gene selection and data transformation may contribute to the differences between the plots.

## Samples I excluded, and why

- No samples were excluded during the current filtering step. All 43 samples were retained.


## Decisions I made


I matched the count matrix columns to the GEO metadata using sample titles rather than `char:sample_id`. All 43 samples matched by title. One sample ID (`01-0022-1`) did not match the corresponding GEO sample ID (`01-0022`), so I documented this discrepancy rather than changing the identifiers without evidence.

I retained all 43 samples because their titles could be matched successfully between the count matrix and GEO metadata.

For gene filtering, I selected a threshold of at least 10 counts in at least 9 samples. This removed low-expression genes while retaining genes expressed in a sufficient number of samples. The number of genes decreased from 27,506 to 19,258.

I checked that all four biomarker genes used in the paper (LEUTX, KHDC1L, PRAMEF2 and TRIM43) passed the filtering threshold.

For PCA, I used the 2,000 most variable genes after filtering and log2-transformed CPM values. I examined the first two principal components, which explained 63.86% and 11.17% of the variance, respectively.

I generated PCA plots coloured by condition, batch, instrument model and the authors' `rnaseq.rank` variable. This allowed me to examine biological and potential technical sources of variation.

I retained the PCA results as descriptive evidence and avoided interpreting the observed associations as proof of causality.
