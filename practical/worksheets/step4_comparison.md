# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

I relied on 2 sentences from the paper methods: "Using DESeq2’s regularized log2 scaling on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4."; "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

From this paragraph, I understood that they used regularized log transformation. First the logarithic transformation is applied then the average for the control group for each biomarker gene expression was computed, then the diffrence between each sample biomarker and the control average was computed for each biomarker, then the sum of the log difference of the 4 biomarkers = biomarker score for each FSHD sample. 

What you could not apply as stated, and the substitute you chose: rlog, substitute variance-stabilizing transformation (VST) (ref: Love, M.I., Huber, W. & Anders, S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 15, 550 (2014). https://doi.org/10.1186/s13059-014-0550-8)

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | | | |
| My score against the deposited score (Spearman) | | | |
| Biomarker expression in the controls | | | |
| STIR-positive biopsies that express DUX4 targets | | | |
| Mean score in MRI-normal and in STIR-positive muscles | | | |
| Score against STIR rating (Spearman) | | | |
| Score against pathology score (Spearman) | | | |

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
