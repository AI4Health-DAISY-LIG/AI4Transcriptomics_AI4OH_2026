# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

So for each sample they took the normalised counts of each gene of the four biomarkers. They calculated its log2, then they substracted from each value the average normalised log2 counts for this gene in the 9 control samples. Finally, they did the sum of the four values within each samples : that's how they obtained a FSHD score for each sample. 

Here's the sentence I've based my response on : "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

What you could not apply as stated, and the substitute you chose: 

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |In the article : 8,5,13,6 and GEO : 10,5,13,6|10, 5, 13, 6|Yes|
| My score against the deposited score (Spearman) | |0.994|Ver high score so almost same ranking than the paper's|
| Biomarker expression in the controls |no for 9 samples|deposited score of -0.78 in 7 controls and above 1 in 2 samples|No|
| STIR-positive biopsies that express DUX4 targets |20/34|23/34|No|
| Mean score in MRI-normal and in STIR-positive muscles |1.38/7.67|3.57/18.17|No|
| Score against STIR rating (Spearman) |0.61|0.564|Yes|
| Score against pathology score (Spearman) |0.63|0.588|Yes|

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
| DUX4 target genes that differ in group 3 |47/54| | |
| DUX4 target genes that differ in group 4 |54/54| | |
| Other genes the paper highlights, and their direction |genes linked to immunity, inflammation, complement system and extracellular matrix| | |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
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
