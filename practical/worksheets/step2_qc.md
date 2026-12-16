# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Miminum expression | At least 10 counts in at least 9 samples | 9 is the smallest group (controls) | 43 samples, 27506 genes | 43 samples, 19258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.

It does not state thresholds. 

Do the four biomarker genes of the paper pass your filter? 

Yes the four biomarkers pass the filter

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
I did not exclude samples.

- Samples 01-0037 and 32-0016 are outliers and could be removed but I decided to keep them because the paper consider them as early ECM/immune disease and also kept them. 

## Decisions I made

-
- PCA with 500,1000, 2000 and 5000 gives similar results, so I choose to keep n-tops = 2000. 
- I choose to Keep the gene filter (>= 10 counts in >= 9 samples) as it is. It correspond to the minimum number of samples and keeps the four biomarkers. the paper gives no rule to follow.
- Joined counts and metadata on GEO title, with an assertion that fails if a sample is lost.
- Kept all 43 samples
- PCA on log2(CPM + 1) of the filtered raw counts,