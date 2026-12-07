# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on:
for each biopsy, I add up the four biomarkers minus their mean in the controls.
Methods: "The FSHD score is evaluated by taking the sum of the four biomarkers'
log2 difference from the control average".

What you could not apply as stated, and the substitute you chose: the paper uses
DESeq2's rlog, which PyDESeq2 doesn't have. I use VST, the closest option.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6 | 10, 5, 13, 6 | Yes |
| My score against the deposited score (Spearman) | | 0.996 | Yes |
| Biomarker expression in the controls | almost none | almost none | Yes |
| STIR-positive biopsies that express DUX4 targets | 20 of 23 | 20 of 23 | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 and 7.7 | 1.7 and 10.0 | Same trend |
| Score against STIR rating (Spearman) | 0.61 | 0.58 | Close |
| Score against pathology score (Spearman) | 0.63 | 0.57 | Close |

My correlations are a bit lower, but the authors' own score gives the same values
with the GEO data. So the paper probably used other MRI ratings.
The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
About 12, with no correction for multiple testing.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

The paper compares each group with the controls using DESeq2, but gives no
version, filter, design or threshold.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD, 9 controls | same | Yes |
| Filtering | not stated | >= 10 counts in >= 5 samples | Can't compare |
| DE method and version | DESeq2, no version | PyDESeq2 | Different tool |
| Design and covariates | not stated | batch + group | Can't compare |
| DUX4 target genes that differ in group 3 | 47 of 54 | the 4 biomarkers are up | Yes |
| DUX4 target genes that differ in group 4 | 54 of 54 | the 4 biomarkers are up | Yes |
| Other genes the paper highlights, and their direction | in 2 group 1 biopsies: matrix genes up, MYF5 and MYOD down | in all of group 1: matrix genes up, MYF5 and MYOD not significant | Partly |

I could only test the 4 biomarkers, not the full list of 54.

## What is missing to reproduce the paper

- **Not matching the data:** the MRI correlations, and the GEO accession
- **Not stated, so I chose:** the gene filter, the design, the threshold and the PCA settings.
- **Stated but not possible for me:** rlog (not in PyDESeq2), and the list of 54 DUX4 targets (in the supplement).

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- **Muscle:** different muscles. No.
- **Age and sex:** controls younger and more often women. No.
- **Batch:** some batches have no controls. Partly.
- **Site:** controls from one site only. No.

Then take one conclusion of the paper and say how far your analysis supports it.

"DUX4 target gene expression was detected only in FSHD-affected muscles." I agree:
no control expresses the biomarkers. But almost half of the FSHD biopsies (groups
1 and 2) don't express them much either.

## What I would ask the authors

1. Which MRI ratings did you use for the correlations?
2. Which filter, design and thresholds did you use for DESeq2?
3. Can you give the age, sex and muscle of each control?

## Choices I made and would defend

- VST instead of rlog: it gives almost the same score.
- Batch in the design: some batches have no controls.
- No sample removed: the paper doesn't remove any, I took all samples.
