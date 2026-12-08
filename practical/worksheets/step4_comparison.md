# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: for each of the 4 genes they take the difference from the control average and add them. "The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."
What you could not apply as stated, and the substitute you chose: PyDESeq2 has no rlog, so I used log2(CPM + 1).

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6 | 10, 5, 13, 6 (groups taken from GEO) | Yes |
| My score against the deposited score (Spearman) | not given | 0.991 | Yes |
| Biomarker expression in the controls | almost no reads | almost no reads (score near 0) | Yes |
| STIR-positive biopsies that express DUX4 targets | 20 of 23 | 20 of 23 | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 and 7.7 | 0.3 and 3.7 | Same trend, smaller values (different transform) |
| Score against STIR rating (Spearman) | 0.61 | 0.603 | Yes |
| Score against pathology score (Spearman) | 0.63 | 0.585 | Close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

I counted 12 in the main text. I did not find any correction for this. With Bonferroni (0.05 / 12 = 0.004), 3 of the significant ones would not pass.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD, 9 controls | 34 FSHD, 9 controls | Yes |
| Filtering | not stated | 10 counts in at least 9 samples | Cannot compare |
| DE method and version | DESeq2, version not given | PyDESeq2 0.5.4 | Similar method |
| Design and covariates | not stated | `~ group`, also with batch | Cannot compare |
| DUX4 target genes that differ in group 3 | 47 of 54 | the 4 biomarkers (I tested only these) | Yes for these 4 |
| DUX4 target genes that differ in group 4 | 54 of 54 | the 4 biomarkers | Yes for these 4 |
| Other genes the paper highlights, and their direction | MYF5 and MYOD1 down in the 2 outliers | also very low in these 2 samples | Yes |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
- not stated anywhere, decided by me (say what you chose);
- stated and matching, but I could not apply it (say why).

- Not matching: my PDF of the paper says the GEO number is "GSExxxxx", not GSE115650.
- Not stated: gene filter (I used 10 counts in 9 samples), cut-off (I used padj < 0.05), batch (I tried with and without).
- Could not apply: rlog is not in PyDESeq2. I did not use the supplementary list of 54 genes.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- Muscle type: controls are all quadriceps. I cannot adjust.
- Batch: controls are only in batches III and IV. I can adjust partly.
- Age and sex: not given for each control. I cannot adjust.
- Controls are family members of patients. I cannot adjust.

Then take one conclusion of the paper and say how far your analysis supports it.

The paper says the DUX4 genes are high in 24 of 34 FSHD samples and very low in controls. My results support this: the 4 genes are up in FSHD with and without batch. But in group 2 only KHDC1L is significant.

## What I would ask the authors

Three questions at most.

1. Did you include batch in your model?
2. Which filter, cut-off and DESeq2 version did you use?
3. Why did you keep the second library (01-0022-1)?

## Choices I made and would defend

- Using log2(CPM + 1): my score is very close to the authors' score (0.991).
- Keeping all 43 samples, like the paper.
