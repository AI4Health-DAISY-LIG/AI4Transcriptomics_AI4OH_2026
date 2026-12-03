# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
- The score is calculated with the log2 difference of each genes relative to the control group average (using DESeq2). The 4 groups represent the lowest to the highest expression from 1 to 4.
"The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."

What you could not apply as stated, and the substitute you chose: 
- PyDESeq2 does not provide the rlog transformation used in the original DESeq2 workflow. To make sure that we take the difference of the library size in the calcul, I chooses to use log2 transformtion of the normalized counts --> log2(normalized counts + 1). (The article do not provide any alternative)

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10 / 5 / 13 / 6| 10 / 5 / 13 / 6 | Yes with the text |
| My score against the deposited score (Spearman) | | 0,995 | Statistically significative |
| Biomarker expression in the controls | very low close to none | very low close to none | Yes |
| STIR-positive biopsies that express DUX4 targets | 20/23 | 20/23 | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 and 7.7 | | |
| Score against STIR rating (Spearman) | 0,61 | 0,573 | close |
| Score against pathology score (Spearman) | 0,63  | 0,574 (n=32)| close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number. 
- The paper reports 12 correlations with associated p-values. The multiple correction is not mentionned.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.
- The paper compares FSHD muscle biopsies with control muscle biopsies, including separate comparisons of the four FSHD expression groups against controls. I followed the same track
- They tried to identify genes associations. I trie to reproduce their experience
- They used RNA sequencing, DESeq2,GOseq and R 3.4. I only used VSCode and their GEO serie
- They didn't explained their treshold and i used 10 counts or more in 9 samples or more
- We used the same genes : TRIM43-LEUTX-PRAMEF2-KHDC1L

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 43 ( 34FSHD and 9 Controls) | 43 ( 34FSHD and 9 Controls) | yes |
| Filtering | Not mentionned | Filter in the pipeline (equal or more than 10counts in 9samples)| |
| DE method and version | DESeq2, R3.4 and Bioconductor 3.5| log2(normalized counts + 1) | |
| Design and covariates | FSHD vs controls | same | |
| DUX4 target genes that differ in group 3 | | | |
| DUX4 target genes that differ in group 4 | | | |
| Other genes the paper highlights, and their direction | | | |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data; In Result part we have 8 samples in group 1 but in the article they mentionned 10 samples
- not stated anywhere, decided by me (say what you chose);
- stated and matching, but I could not apply it (say why).

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-

Then take one conclusion of the paper and say how far your analysis supports it.

## What I would ask the authors

Three questions at most.

## Choices I made and would defend

-

