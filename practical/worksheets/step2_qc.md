# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| |>= 10 counts in >= 5 samples|DESeq2 recommended rule (10 counts, smallest group size = Group2_FSHD, n = 5). The 4 biomarkers pass. I've tested "counts>=30" : 17049 / 27506 genes kept, biomarkers still pass and PCA variances are still very similar, but I would rather keep the recommended count value, if it's too high analysis will be oriented toward the 4 biomarkers rather than a non-exhaustive analysis. |27506 genes and 43 samples|20455 genes and 43 samples|

Does the paper state its thresholds? Quote them if it does, say so if it does not. It is not clearly stated in the paper. 
Do the four biomarker genes of the paper pass your filter? TRIM43 (ENSG00000144015), LEUTX (ENSG00000213921), PRAMEF2 (ENSG00000120952) and KHDC1L (ENSG00000256980) pass the filter. 

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: 
![alt text](image.png)
- PCA coloured by each technical variable: 
![alt text](image-1.png)
![alt text](image-2.png)
![alt text](image-4.png)
- PCA coloured by the authors' group (`rnaseq.rank`): 
![alt text](image-3.png)

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

Variables that separates samples on PC1 : For the condition variable, controls lie at the negative end of PC1, together with most group 1 samples (controls all have negative values for PC1). The rnaseq_rank variable separates controls and groups 1 to 4 from left to right. PC1 follows the author's group, the more you go to the right, the more increasing DUX4 activity.
For the batch variable, PC1 doesn't seem to separate any group except for the batch I, but it could be explained by the fact that mostly Group4_FSHD samples, with the highest DUX4 activity, were processed in this batch.

There is no variable separating samples on PC2. However, I noticed that samples 32-0016 and 01-0037 have very high negative scores on this axis compared to all other samples : (-52.753332081992596 and -65.32636873860997). They also have high postive scores for PC1 (located on far-right) : the two samples pull both axes at once. 

PC1 explains 63.8 % of variance and PC2 explains 11.2 % of variance (from 'pca_variance.csv'). 

Compare your PCA with Figure 3 of the paper. The same or not, and why:

The two figures are globally alike : controls are clustered to the left and groups 1 to 4 follow the same distribution on the author's PC1 axis than on mine. The samples 01-0037 and 32-0016 are located top right on figure 3, they carry almost entirely PC2 and they pull both axis, just like in my figure. 
The only difference would be the scale of the axis, my axis have a bigger scale. This would be due to the fact that the authors transformed their results with rlog (cf figure 1) wheras I used log2 with 2000 genes.
In the article, the samples have mostly negative values for PC2 whereas my samples have mostly positive values for PC2. But if you invert PC2 axis, it's basically the same. However, you should note that the sign for the PCA scores (positive or negative) are choosen randomly : what really matter is the distribution on the axis. 

## Samples I excluded, and why

- I decided not to exclude any sample. For instance, not to exclude samples 01-0037 and 32-0016 because the authors kept them and they give a biological reason for why they are isolated on the PCA, it's not a technical error and excluding them would be cherry picking and leaving out important results. "Samples 01-0037 and 32-0016 had very low or undetectable expression of DUX4-regulated candidate biomarker genes; however, gene set enrichment analysis (GSEA) showed that these samples were enriched in genes associated with extracellular matrix, inflammatory response, immune response and development and differentiation when compared to the control samples." (cf Results)
-I also decided not to exclude sample 01-0022-1 because there is no biological reason to do so and 01-0022-1 and 01-0022 were likely the same sample. 

## Decisions I made

-On line 40, replaced "key = "char:sample_id" if "char:sample_id" in samples.columns else "title"" by "key = "title"", therefore no more the warning message "[warn] 1 count column(s) dropped, no GEO record under that name: ['01-0022-1']" I did this in order to keep sample 01-0022-1 in the study because for me 01-0022-1 and 01-0022 are the same sample and I see no reason to remove it. 
-On line 99, I decided to keep "min_count = 10". I've tested "counts>=30" : 17049 / 27506 genes kept, biomarkers still pass and PCA variances are still very similar, but I would rather keep the recommended count value (cf DESeq2), if it's too high analysis will be oriented toward the 4 biomarkers rather than a non-exhaustive analysis.
-On line 100, replaced "min_samples = int(meta["condition"].value_counts().min())" by "min_samples = 5". I did this because the smallest group is group2 and not the control group. I was afraid that with min_sample = 9, I could miss a biomarker only expressed in group 2. 
-On line 115, I decided not to change "n_top = 2000". I tried with "n_top = 500" and "n_top = 1000" and it doesn't really change the distribution on the PCA axis. For PCA with only the 500 first genes, PC1 = 58 % and PC2 = 16%, for 1000 genes, PC1 = 62 % and PC2 = 13 %, so doesn't really make a big difference. The structure stays the same for 500, 1000 and 2000 genes. 
