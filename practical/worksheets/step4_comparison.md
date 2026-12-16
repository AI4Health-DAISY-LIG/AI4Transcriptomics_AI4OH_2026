# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
What you could not apply as stated, and the substitute you chose: 

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | G1 : 10, G2 : 5, G3:13, G4:6 | Same | Yes |
| My score against the deposited score (Spearman) | Reference (GEO rnaseq.score) | 0.991, n=34 | Yes |
| Biomarker expression in the controls | very low, 0 for most biomarkers | median score -0.01 | Yes |
| STIR-positive biopsies that express DUX4 targets | 20/23 | |  |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: 1.4, STIR-positive: 7.7 | | |
| Score against STIR rating (Spearman) | 0.610 | 0.603 | Yes |
| Score against pathology score (Spearman) | 0.630 | 0.585 | Yes,close values |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD biopsies and 9 control biopsies for RNA-seq | 34 FSHD and 9 controls (43 total) | Yes |
| Filtering |  the paper does not specify a DE low-count filtering threshold | Removed genes with fewer than 10 counts in at least 9 samples; 19,258 genes retained | No |
| DE method and version | 	DESeq2  R 3.4  | PyDESeq2 0.5.4 | Not entirely |
| Design and covariates | No batch | ~ batch + group | No |
| DUX4 target genes that differ in group 3 | 47/54 | 34 | Mostly yes |
| DUX4 target genes that differ in group 4 | 54/54 | 34 | Mostly yes |
| Other genes the paper highlights, and their direction | COMP, TNC, COL19A1, C1QB and CCL18 are upregulated | COMP, PLA2G2A, PRG4, TNC, TNMD and CDKN1A upgraded in FSHD vs controls | Mostly yes |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
    - GSExxxxx instead of GEO accession GSE115650
    - Sample 01-0022 and 01-0022-1 assumed the same

- not stated anywhere, decided by me (say what you chose) : 
    - exact filtering threshold
    - complete model formula and covariates
- stated and matching, but I could not apply it (say why).
    - Used log2(CPM+1) instead of rlog because not available in python


The rule that turns the four-gene score into the authors' groups 1 to 4, and the paper's gene lists as a file (paper_claims.csv was filled by hand).




## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-

Several factors could contribute to expression differences independently of FSHD:
- Muscle type: all controls were quadriceps, whereas FSHD biopsies included quadriceps, gastrocnemius, tibialis anterior and hamstring. This is a potential confounder. The deposited metadata identify muscle type, so I can examine its distribution and potentially include it as a covariate. However, because there are no control samples from the other muscle types, the effect of disease cannot be cleanly separated from muscle type for all comparisons.
- Age: the control group was younger on average than the FSHD group. If age is available in the metadata, it can be included as a covariate, although the small sample size may limit the reliability of adjustment.
- Sex: the proportions of males and females differ between the groups. If sex is recorded, it can be included as a covariate, subject to the sample size and model design.
- Recruitment and sample collection: the biopsies came from different individuals and potentially different recruitment or collection contexts. Available metadata can be checked for site or batch effects, but unrecorded technical differences cannot be adjusted for.
- Biopsy selection: FSHD muscles were selected using MRI characteristics, with STIR-positive muscles preferentially biopsied when possible. This means the FSHD biopsies are not necessarily representative of all FSHD muscles.

Then take one conclusion of the paper and say how far your analysis supports it.

The paper concludes that STIR-positive muscles are more likely to show DUX4 target gene expression and have higher biomarker scores. My analysis supports this conclusion: the correlation between the biomarker score and STIR rating was 0.603, compared with 0.610 in the paper. The close agreement suggests that I reproduced this relationship reasonably well. However, this is an association, not proof that STIR signal causes DUX4 expression. Differences in score calculation and the limited sample size should also be considered.

## What I would ask the authors

Three questions at most.

What exact DESeq2 version, design formula, covariates and adjusted p-value threshold were used for each differential-expression comparison?
What does the suffix in 01-0022-1 mean ? Is it the same as 01-0022 ? 
What was the filtering threshold ? 

## Choices I made and would defend

-
- I used metadata title to match the samples to the count matrix because it matched the count-matrix column names. I checked the matching before proceeding.
- I filtered genes using a threshold of at least 10 counts in at least 9 samples. This retains genes expressed in at least the size of the smallest condition group while removing genes with very low counts.