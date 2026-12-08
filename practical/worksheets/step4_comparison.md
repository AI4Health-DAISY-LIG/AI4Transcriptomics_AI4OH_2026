# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
The authors applied DESeq2’s rlog transformation to four DUX4 biomarkers: LEUTX, KHDC1L, PRAMEF2 and TRIM43.
"Using DESeq2’s regularized log2 scaling on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4; The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

What you could not apply as stated, and the substitute you chose: 
I used log₂(PyDESeq2-normalized counts + 0.5) in place of rlog. I kept the same four genes and the same control-centred scoring formula.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10,5,13,6(amount)| 10,5,13,6| same counts|
| My score against the deposited score (Spearman) | rnaseq.score | 0.994 | very similar |
| Biomarker expression in the controls | very low | very low | yes |
| STIR-positive biopsies that express DUX4 targets | 20(groups 2–4)/23 (87%) | 20/23 (87%) | yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4, 7.7 | 3,57, 18.17 | yes |
| Score against STIR rating (Spearman) | 0.61 | 0.564,n=34 | yes |
| Score against pathology score (Spearman) | 0.63 | 0.588, n=32 | yes |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

11 Spearman correlations with reported p-values are in the main text. The authors did not report a multiple-testing correction for these correlation tests.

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
