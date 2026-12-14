# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
|count filter |min.10 counts in at least 9 samples|min_count = 10; min_samples = 9 (the smallest group size, control)|Removes genes with very low counts while using the smallest condition group as the min of samples; all 4 genes are kept|43 samples; 27 506 genes|43 samples; 19 258 genes|

Does the paper state its thresholds? Quote them if it does, say so if it does not.

The paper does not specify a numerical gene-count filtering threshold in the methods reviewed (in the section of Methods - filtering unqualified reads and RNA-seq processing pipeline). But, when the link provided in the paper was opened, in the scripts>makeSE.R => the authors' analysis code applies filters: rowSums(assays(se)[[1]]) > ncol(se) before PCA, and rowSums(assays(se)[[1]]) > 20 for the sanitized dataset.
Finally, the threshold used here (min.10 counts in at least 9 samples) was already implemented in the script.
Do the four biomarker genes of the paper pass your filter? Yes, all 4 biomarker genes (PRAMEF2, TRIM43, KHDC1L, and LEUTX) passed the filter and were kept in the filtered count table.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition:  PC1 = 63.86% of the variance and PC2 = 11.17% . Control samples' dots are concentrated on the left, while FSHD samples are more widely distributed. The two conditions are partially separated, however some overlaps are notied.
- PCA coloured by each technical variable:
batch: the overlaps are noticed (like iii and iv groups, for instance), but separate clusters also can be highlighted
- PCA coloured by the authors' group (`rnaseq.rank`): the overlap of dots of 1.0, 2.0 and no value is noticeable, meanwhile dots corresponding for 4.0 are represented as the separate dictribution (concentrated on the right of the graph). also, some samples of 1.0 are noticed close to the x-axis = PC2 almost close to 0

- PCA coloured by batch: Samples from different batches partially overlap, although some regions show a predominance of particular batches. A batch effect can be considered.

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.
PC1 (63.86% of variance) shows partial separation by condition, with control samples mainly on the left and FSHD samples more widely distributed towards the right. PC2 (11.17% of variance) shows a clearer separation of the authors' groups, particularly group 4, which is shifted towards higher PC2 values. The groups partially overlap, and a possible batch effect should also be considered.

Compare your PCA with Figure 3 of the paper. The same or not, and why:
Regarding the similarties: Both PCA plots show some structure in the distribution of samples. The control samples tend to cluster together, while FSHD samples show more variability. The authors' groups also show differences in their distribution, with group 4 appearing more clearly separated (in comparison to group 3)


## Samples I excluded, and why
All 43 samples were kept, hence, nothing was excluded
However, I noticed that there some outliers based on the legend under the Figure 3 in the paper: "Principle component analysis based on total RNA sequencing data. Colors identify groups defined in Figure 1 based on the key at the bottom of this figure.
Although FSHD groups 1, 2, 3 and 4 generally show progressively distinction from the group 1 controls, samples 01-0037 and 32-0016 represent outliers in the FSHD
group 1 samples"

## Decisions I made
-gene-count filter (that was already implemented in the script) was applied = min 10 counts in at least 9 samples. The threshold that was in author's code was not used.
-all 43 samples were kept, 19 258 of the 27 506 genes were retained
-all 4 biomarkers of the paper passed the filter
