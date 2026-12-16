# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
|gene expression |10 counts in 5 samples as minimum | To remove genes with very low expression ( the smallest subgroup has 5 samples)|43 samples, 27506 genes | 43 samples, 20455 genes|

Does the paper state its thresholds? Quote them if it does, say so if it does not.
The paper does not give a specific threshold for gene filtering. I initially kept genes with at least 10 counts in 9 samples (19258 genes retained). After peer review I changed the minimum to 5 samples because my smallest subgroup contains 5 samples and so with this new filter I kept 20455 genes.

Do the four biomarker genes of the paper pass your filter? 
Yes, all four biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43) passed the filter. I used their Ensembl IDs because the counts file does not contain gene names.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: pca_by_condition.png
- PCA coloured by each technical variable:  pca_by_batch.png, pca_by_instrument_model.png
- PCA coloured by the authors' group (`rnaseq.rank`): pca_by_rnaseq_rank.png

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

PC1 explains 63.81% of the variance and PC2 explains 11.17%

For PC1, the batch has a higher R² (0.31) than the condition (0.20), but the batches are quite mixed on the PCA. Inflammation is also associated with PC1 (R² = 0.40).

PC2 seems mainly related to the RNA-seq groups (rnaseq.rank, R² = 0.49), and also to the pathology score (R² = 0.43).

These results show some associations, but no variable completely explains the separation on PC1 or PC2.

Compare your PCA with Figure 3 of the paper. The same or not, and why:

my PCA is not  the same as figure 3 of the paper but the general results are similar. Controls are mostly on the left while FSHD samples are more spread out. We can see that the RNAseq groups are progressively separated and we can see the same two outliers (01-0037 and 32-0016).

The position of some samples is different especially on PC2. PC1 explains 63.81% of the variance compared to 38% in the paper, and PC2 explains 11.17% compared to 14% in the paper.

These differences could be due to my preprocessing choices (the log2 CPM normalization and the selection of the 2000 most variable genes)

## Samples I excluded, and why

I didn't exclude any samples ( kept all 43 samples)
Two samples (01-0037 and 32-0016) are outliers in my PCA, but they are also described in the paper and kept by the authors. I decided to keep them because their differences may be biological rather than technical.

## Decisions I made

I used the title column to match the counts with the GEO metadata and keep all 43 samples.

I chose to keep genes with at least 10 counts in 5 samples to remove genes with very low expression. All thet four biomarkers passed the filter

For the PCA, I kept the default log2 CPM normalization and the 2000 most variable genes used in the script, I also tried the PCA with 1000 genes instead of 2000 but the results were  similar so I kept 2000 genes 
**PCA by condition with 2000 genes**
![PCA by condition with 2000 genes](image.png)

**PCA by condition with 1000 genes**
![PCA by condition with 1000 genes](image-3.png)

**PCA by RNA-seq group with 2000 genes**
![PCA by RNA-seq group with 2000 genes](image-1.png)

**PCA by RNA-seq group with 1000 genes**
![PCA by RNA-seq group with 1000 genes](image-2.png)
I kept the two outliers because they may represent biological differences

I observed a possible batch effect on PC1 (R² = 0.31)
