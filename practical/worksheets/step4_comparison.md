# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

So for each sample they took the normalised counts of each gene of the four biomarkers. They calculated its log2, then they substracted from each value the average normalised log2 counts for this gene in the 9 control samples. Finally, they did the sum of the four values within each samples : that's how they obtained a FSHD score for each sample. 

Here's the sentence I've based my response on : "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

What you could not apply as stated, and the substitute you chose: 

DESeq2's rlog is not available in python library pyDESeq2 so I had to use log2 + 0.5

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |In the article : 8,5,13,6 and GEO : 10,5,13,6|10, 5, 13, 6|Yes for GEO but not the paper|
| My score against the deposited score (Spearman) ||0.994|Very high score so almost same ranking than the paper's|
| Biomarker expression in the controls |zero reads for most biomarkers, a few reads in some controls|deposited score of -0.78 in 7 controls and above 1 in 2 samples|Yes|
| STIR-positive biopsies that express DUX4 targets |20/23|20/23|Yes|
| Mean score in MRI-normal and in STIR-positive muscles |1.4/7.7|1.38/7.67|Yes|
| Score against STIR rating (Spearman) |0.61|0.564|No|
| Score against pathology score (Spearman) |0.63|0.588|No|

The paper gives several of its correlations a p-value. Count the correlations it reports, and say whether the authors corrected for that number.

t1 rating and fat fraction DIXON (rs = 0.65, P < 0.001)
pathology and t1 score (rs = 0.61, P < 0.001)
pathology and fat fraction t1 (rs = 0.58, P = 0.001)
pathology and fat fraction with t1=0 (rs = 0.35, P = 0.14)
pathology and STIR score (rs = 0.42, P = 0.017)
pathology and RNA (rs = 0.63, P < 0.001)
t1 and RNA score (rs = 0.49, P = 0.005)
t1 and RNA rank  (rs = 0.47, P = 0.008)
fat fraction and RNA score (rs = 0.34, P = 0.06)
fat fraction and RNA rank  (rs = 0.32, P = 0.08)
STIR and RNA score (rs = 0.61, P < 0.001)
STIR and RNA rank (rs = 0.63, P < 0.001)

I did not find anything in the article about correction.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used |34 FSHD + 9 controls|34 FSHD + 9 controls|Yes|
| Filtering |Not said|>10 counts in >5 samples|IDK|
| DE method and version |DESeq2|pyDESeq2 version 0.5.4|No|
| Design and covariates |Not said|condition|IDK|
| DUX4 target genes that differ in group 3 |47/54|46/50|Yes, one of them must have been removed by gene filtering|
| DUX4 target genes that differ in group 4 |54/54|50/50|Yes, I think that my gene filtering removed 4 DUX4 target genes|
| Other genes the paper highlights, and their direction |18 genes overexpressed |18 significantly overexpressed|Yes|

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;

    -On GEO 10 samples in group 1 but in the paper it is said that there is 8 samples in group 1
    -No histology score for 3 samples in the article and for 2 samples on GEO
    -GEO ref was not corrected in the article, it is still GEOxxxxx

- not stated anywhere, decided by me (say what you chose);

    -key = "title" in script 2
    -Gene filtering rule
    -study design (I choose without batch)
    -What does STIR+ and MRI normal mean and how to compare them
    

- stated and matching, but I could not apply it (say why).

    -rlog instead of log2 + 0.5, beacause it does not exist in the library pyDESeq2
    -I had to use pyDESeq2 instead of DESeq2 (DESeq2 is for R coding and pyDESeq2 for python)
    -hierarchical clustering of samples in groups, I couldn't recalculate the groups myself, I had to use the groups already made by the authors

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-Tissue sample, no I couldn't adjust because it is not said on GEO which sample comes from which muscle 
-Batch, too hard to separate from the condition (cf PCA by batch) for me to include it in the study design
-sex and age, no because not available for controls
-Where the sampling was made, no because it is not said, I could only make the hypothesis based on samples name begining with -01 or -32

Then take one conclusion of the paper and say how far your analysis supports it.

I choose the following conclusion : "Although 10 of the FSHD muscle biopsies did not show DUX4-target gene expression, these muscles did show elevated expression of extracellular matrix, inflammation and immune response genes"

In fact, when I checked in step_3 for the adjusted p-values of group1 samples for the 4 biomarkers, I saw that they were way above 0.5, so they were not differentially expressed between group1 and control. 

[G1_vs_Control] claimed genes: 18  found in my results: 18
[G1_vs_Control] significant in my results (padj < 0.05): 17
[G1_vs_Control] same direction as the paper: 18

That means that the 18 genes linked to extracellular matrix, inflammation and immune response genes that were presented in the paper are in fact overexpressed in group1 when I reproduced the study (all expect for 1 gene).

However, I can't check if extracellular matrix, inflammation and immune response genes are in fact overexpressed particularly in samples 01-0037 and 32-0016. 

## What I would ask the authors

-Why does the paper state 8 samples for group 1 whereas they are 10 samples for group 1 on GEO?
-Why samples 01-0022 and 01-0022-1? 

## Choices I made and would defend

-In script 2, I choose "key = title" so that sample 01-0022-1 wouldn't be excluded. 
-I choose the following gene filtering ">10 counts in >5 samples" because the smallest group was composed of 5 samples, not 9. One of the consequences is that 4 DUX4 target genes were removed.
-In script 2, I kept n_top = 2000 because there was no significant differences when I did the test for 500 and 1000. 
-I excluded 0 sample
-I exluded batch from my study design (PCA by batch and checked differences with my two commits on github)
-Choose log2 + 0.5 instead of rlog because it wasn't available in the python library and still, correlation of 0.994 with deposited score
