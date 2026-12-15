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
| Samples used | 43 | 43 | yes |
| Filtering | The accompanying makeSE.R retained genes with a total raw count >20 across the retained samples | genes with ≥12 raw counts in ≥9 samples | different filtering thresholds|
| DE method and version | DESeq2 in R | PyDESeq2 on filtered raw counts | different implementation|
| Design and covariates | author used ~ pheno_type for group-versus-control comparisons and did not include batch | ~ batch + group for the group comparisons and ~ batch + condition for the pooled comparison | different formula|
| DUX4 target genes that differ in group 3 | 4(LEUTX,KHDC1L,PRAMEF2,TRIM43) up | 4(LEUTX,KHDC1L,PRAMEF2,TRIM43) up | yes |
| DUX4 target genes that differ in group 4 | 4(LEUTX,KHDC1L,PRAMEF2,TRIM43) up | 4(LEUTX,KHDC1L,PRAMEF2,TRIM43) up | yes |
| Other genes the paper highlights, and their direction | 2(PRG4,COMP), up | 2(PRG4,COMP), up | yes |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;

Figure 3 labels one biopsy 01-0022, while the raw count matrix and GEO sample title use 01-0022-1. I matched counts to the metadata using GEO sample titles and retained the biopsy.

- not stated anywhere, decided by me (say what you chose);

I could not confirm how many genes were used for the published PCA. I used the 500 most variable genes for my PCA.

- stated and matching, but I could not apply it (say why).

The paper used DESeq2’s rlog for the DUX4 score. I used log₂(PyDESeq2-normalized counts + 0.5) because PyDESeq2 does not provide rlog.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

1. Controls were present only in batches III and IV, while FSHD biopsies were present in all four batches. To adjust it, I included batch in the DE model.
2. Muscle sampled. All controls came from the quadriceps, while FSHD biopsies came from several muscles. Can't be adjusted because muscle information for each FSHD biopsy is missing.
3. Age and sex. The paper reports different age and sex distributions for the two groups. Can't be adjusted, individual age and sex values were missing for controls.

Then take one conclusion of the paper and say how far your analysis supports it.

My analysis supports the paper’s finding that STIR-positive FSHD biopsies tend to have higher DUX4 scores. The mean score was 18.17 in STIR-positive biopsies and 3.57 in MRI-normal biopsies. The association with STIR rating was positive (Spearman ρ = 0.564, n = 34),which is consistent with the paper’s ρ = 0.61.

## What I would ask the authors

Three questions at most.

Could you provide the exact muscle sampled for each biopsy and the individual age and sex values for the controls?
what's the gene and sample' s filtering thresholds before downstream analysis?
For Figure 3, how many genes did you use for PCA?

## Choices I made and would defend

-I included batch in the main DE models because controls were present only in batches III and IV.
-I matched samples using GEO titles because all 43 count columns matched, including 01-0022-1.
