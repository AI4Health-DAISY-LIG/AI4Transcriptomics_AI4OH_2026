# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
|gene expression |10 counts in 9 samples as minimum | To remove genes with very low expression|43 samples, 27506 genes | 43 samples, 19258 genes|

Does the paper state its thresholds? Quote them if it does, say so if it does not.
The paper mentions filtering low-quality reads, but does not give a specific threshold for gene filtering. So I chose to keep genes with at least 10 counts in 9 samples.

Do the four biomarker genes of the paper pass your filter? 
Yes, all four biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43) passed the filter. I used their Ensembl IDs because the counts file does not contain gene names.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: 
- PCA coloured by each technical variable: 
- PCA coloured by the authors' group (`rnaseq.rank`): 

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

Compare your PCA with Figure 3 of the paper. The same or not, and why:

## Samples I excluded, and why

-

## Decisions I made

-
