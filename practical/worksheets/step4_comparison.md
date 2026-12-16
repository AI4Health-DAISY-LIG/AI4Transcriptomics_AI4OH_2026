# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
For each biopsy, the authors compare the expression of LEUTX, KHDC1L, PRAMEF2 and TRIM43 with the mean expression of each gene in the nine controls. 

They add the four log2 differences to give one score per biopsy: 
"The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average"

What you could not apply as stated, and the substitute you chose: 
I could not use rlog in PyDESeq2, so I used log2(CPM + 1) instead.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | Geo: 10, 5, 13 and 6,respectively|10, 5, 13 and 6 using the deposited assignments | Yes
| My score against the deposited score (Spearman) | GEO: rnaseq.score |ρ = 0.991 |
| Biomarker expression in the controls |Most markers had 0 reads|Median score −0.01 (range −0.01 to 0.06)|No
| STIR-positive biopsies that express DUX4 targets | 20/23 in groups 2–4 | 20/23 using GEO groups|Yes
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 (SD 2.4) and 7.7 (SD 5.7)| 0.30 (SD 0.78) and 3.67 (SD 3.98) |Not exactly 
| Score against STIR rating (Spearman) | ρ = 0.61 P < 0.001 | ρ = 0.603 |Not exactly
| Score against pathology score (Spearman) | ρ = 0.63 P < 0.001| ρ = 0.585 |Not exactly

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
12 correlations ; No multiple testing corrections

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

All FSHD vs control:
Without batch: 6558 ; With Batch: 3544 
Group 1 vs control:
Without batch: 3150 ; With Batch: 787
Group 2 vs control:
Without batch: 366 ; With Batch: 209
Group 3 vs control: 
Without batch: 3809 ; With Batch: 1888
Group 4 vs control: 
Without batch: 9615 ; With Batch: 6106

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD and 9 controls | 34 FSHD and 9 controls | Yes |
| Filtering | More than 20 counts in totat| At least 10 counts in nine sample | No |
| DE method and version | DESeq2 1.16.1 | PyDESeq 2 0.5.4 |Not exactly|
| Design and covariates | No batch| Adjusted for sequencing batch | No |
| DUX4 target genes that differ in group 3 | 47 | 34 | No |
| DUX4 target genes that differ in group 4 | 54 | 34 | No |
| Other genes the paper highlights, and their direction | Lower MYF5 and MYOD1 expression and higher expression of complement genes (such as C1QB) and extracellular matrix genes (such as COL1A1) | C1QB and COL1A1 were significantly higher. MYF5 was lower and MYOD1 higher, but no significant | Not exactly|

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data: Different spearman correlations with STIR and pathology
- not stated anywhere, decided by me (say what you chose): I used all available pairs for each correlation
- stated and matching, but I could not apply it (say why): I could not reproduce the original clustering, so I reused the GEO groups

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

Age, sex, muscle sampled, biopsy source and sequencing batch
With the available data, I could only adjust for sequencing batch

Then take one conclusion of the paper and say how far your analysis supports it.
My results support the authors’ conclusion that higher STIR ratings are associated with higher DUX4 target expression (ρ = 0.603)

## What I would ask the authors: 

- Did you check whether sequencing batch affected the differential expression results?
- Did you check whether age and sex affected the results?
- Would a different gene-filtering threshold change the number of significant DUX4 targets?

## Choices I made and would defend

- I adjusted for sequencing batch because its distribution differed between FSHD and controls.
- I reused the GEO groups to compare the same biopsies as the paper.
- I used Spearman correlations to compare rankings despite the different score scales.

