# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| | | | | |

Thershold: >= 12 counts in >= 9 samples.

genes before: 27506
genes after: 18726

sample (before and after): 43

Does the paper state its thresholds? Quote them if it does, say so if it does not.
Do the four biomarker genes of the paper pass your filter? 

4 biomarkers remained in the filtered file.
The preprocessing of RNA-Seq data in paper started with filtering unqualified reads, followed by trimming Illumina universal adapter using Trimmomatic-0.32. 
In the scipt of paper, they also kept genes with greater than 20 counts across all samples.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: 
Controls and FSHDs cluster separately, while FSHD samples are more widely distributed but partially mixed with controls; PC1 and PC2 explained 58% and 16% of the variance.
- PCA coloured by each technical variable: 
Batch I shows little separation, but samples from other batches largely overlap(All samples have the same instrument model).
- PCA coloured by the authors' group (`rnaseq.rank`): 
Groups with higher RNA-seq ranks generally lie further from the controls. Group 4 shows clear separation, while two Group 1 samples (01-0037 and 32-0016) appear as potential outliers(they are still kept in downstream analysis).


Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

The condition variable separates the samples most in PC1 and PC2. Condition showed partial separation along PC1 (58% of the variance), with controls clustered at the lower end of PC1. There was no clear separation by condition along PC2 (16%).

Compare your PCA with Figure 3 of the paper. The same or not, and why:

They are not same. Their shape are different, my PC1 and PC2 explained 58% and 16% of the variance, compared with 38% and 14% in figure3.
The differences might caused by the different filtering parameters, different PC methods (author used DESeq2's rlog matrix, different with ours),
different genes that used for PCA (Our script used the 500 genes with the largest variance)

## Samples I excluded, and why

no samples are excluded.

## Decisions I made

min counts: 12
I chose a minimum count threshold of 12 raw counts in at least 9 samples because it was the highest value that retained all four DUX4 biomarkers while removing more low-count genes.
keep sample '01-0022-1' by identifying samples using 'title';
The number of n_top was changed to 500, aimed to make PCA using the most variable 500 genes, and the grouping might be clearer. 
