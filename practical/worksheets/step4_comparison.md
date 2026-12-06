# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
What you could not apply as stated, and the substitute you chose: 

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6 | 10, 5, 13, 6 (the authors' groups from GEO, used as they are) | Yes |
| My score against the deposited score (Spearman) | not given (the deposited score is the reference) | 0.991 (n = 34) | Yes, very close |
| Biomarker expression in the controls | zero reads for most of the genes, all below 0.1 RPKM | 7 to 9 of the 9 controls have 0 counts for each gene, highest value 0.04 CPM; my score from -0.01 to 0.06 | Yes |
| STIR-positive biopsies that express DUX4 targets | 20 of 23 (87%) | 20 of 23 (STIR rating above 0, groups 2 to 4) | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 (SD 2.4) and 7.7 (SD 5.7) | my score: 0.3 (SD 0.8) and 3.7 (SD 4.0); deposited score: 1.4 (SD 2.6) and 7.7 (SD 5.9). MRI-normal = STIR and T1 rating 0 (n = 10), STIR-positive = STIR rating above 0 (n = 23) | Same direction; my values are smaller because I use log2 CPM instead of rlog |
| Score against STIR rating (Spearman) | 0.61 (P < 0.001) | 0.603 (n = 34) | Yes |
| Score against pathology score (Spearman) | 0.63 (P < 0.001) | 0.585 (n = 32) | Close, a bit lower |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | | | |
| Filtering | | | |
| DE method and version | | | |
| Design and covariates | | | |
| DUX4 target genes that differ in group 3 | | | |
| DUX4 target genes that differ in group 4 | | | |
| Other genes the paper highlights, and their direction | | | |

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
