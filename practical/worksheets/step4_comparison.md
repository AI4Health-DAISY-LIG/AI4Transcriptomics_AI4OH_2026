# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
The authors used four biomarkers: LEUTX, KHDC1L, PRAMEF2 and TRIM43. They applied the rlog transformation, calculated the difference between each biomarker's expression and its average expression in the controls, and then added these four differences to obtain the FSHD score.

In the RNA-Seq analysis section, the authors state:

"The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."
What you could not apply as stated, and the substitute you chose: 
I could not use the rlog transformation because it is not available in PyDESeq2. Instead, I used log2(CPM + 1). CPM allows me to compare gene expression between samples that have different total numbers of sequencing reads. The log transformation reduces the gap between high and low expression values. I added 1 because some genes have zero counts and the logarithm of zero is not defined.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | G1: 10, G2: 5, G3: 13, G4: 6 | G1: 10, G2: 5, G3: 13, G4: 6 | Yes |
| My score against the deposited score (Spearman) | Reference score | 0.991 | Yes, strong correlation |
| Biomarker expression in the controls | Very low expression | Score close to 0 (median: -0.01) | Yes |
| STIR-positive biopsies that express DUX4 targets | 20/23 (87%) | 20/23 (87%) | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: 1.4, STIR-positive: 7.7 | MRI-normal: 0.304, STIR-positive: 3.667 | Partially, same trend but different values |
| Score against STIR rating (Spearman) | 0.610 | 0.603 | Yes, very similar values |
| Score against pathology score (Spearman) | 0.630 | 0.585 | Yes, similar values |

I used a Mann-Whitney U test to compare the MRI-normal and STIR-positive groups. The difference was statistically significant (p = 0.000484), which supports the same trend reported in the paper.

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
I counted 12 correlations with p-values in the main text. Supplementary Figure S7 also shows 36 correlations between 9 variables. I did not find any mention of a correction for multiple testing. some correlations may appear in both the main text and Figure S7, so I did not add the two numbers together. Without correction for multiple testing, the risk of false positives increases

To check the impact of multiple testing, I applied Bonferroni and Benjamini-Hochberg corrections to my eight correlations. Before correction, 7 correlations were significant. After Bonferroni correction, only 6 remained significant, compared to 7 with Benjamini-Hochberg. The correlation with T1 was no longer significant after Bonferroni correction (p = 0.087). This shows that the choice of correction can affect the interpretation of the results. However, the main correlations with STIR and pathology score remained significant with both methods.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD samples and 9 controls | 34 FSHD samples and 9 controls | Yes |
| Filtering | Exact filtering threshold not confirmed | At least 10 counts in at least 9 samples | Cannot confirm |
| DE method and version | DESeq2, R 3.4, Bioconductor 3.5 | PyDESeq2 0.5.4 | Similar method, different software |
| Design and covariates | Exact design and covariates not confirmed | ~ batch + condition and ~ batch + group | Cannot confirm |
| DUX4 target genes that differ in group 3 | 47 out of 54 genes | 34 significant genes | Partially (72.3%) |
| DUX4 target genes that differ in group 4 | 54 out of 54 genes | 34 significant genes | Partially (63.0%) |
| Other genes the paper highlights, and their direction | COMP, TNC, COL19A1, C1QB and CCL18 are upregulated | All 5 genes are upregulated, but only 4 are significant. COL19A1 is not significant (padj = 0.05787) | Partially |

I noticed that all DUX4 target genes that I found in my filtered data were significant and had the same direction of expression as in the paper. However, some genes were removed during my filtering step, which could explain why I found fewer significant genes than the authors.

## What is missing to reproduce the paper

List each missing element and classify it:

- Stated in the paper but not matching the deposited data:
  The Methods section mentions GSExxxxx instead of the actual GEO accession GSE115650.

- Not stated anywhere, decided by me:
  I could not confirm the exact filtering threshold or the design used by the authors. I chose to keep genes with at least 10 counts in at least 9 samples and to include the batch in my design.

- Stated and matching, but I could not apply it:
  I could not use rlog because it is not available in PyDESeq2. I used log2(CPM + 1) instead. I also used PyDESeq2 0.5.4 instead of DESeq2 in R.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- Batch: Batches I and II only contain FSHD samples. I included the batch in my design to reduce its influence.
- Age: Age can influence gene expression, but this information is missing for the control samples.
- Sex: Sex can also influence gene expression, but this information is missing for the control samples.
- Cellular composition: The biopsies may contain different proportions of muscle, fat and immune cells. I could not adjust for these differences because the required information was not available.
- Muscle type: All control biopsies were taken from the quadriceps, while FSHD biopsies were taken from different muscles. This could influence gene expression. I could not adjust for it using the available GEO metadata

Then take one conclusion of the paper and say how far your analysis supports it.
The authors found higher biomarker scores in STIR-positive muscles. I found the same trend, with a correlation of 0.603 compared to 0.610 in the paper. My results confirm this observation, even though I used a different transformation. However, correlation does not mean causation.

## What I would ask the authors

Three questions at most.
- What filtering threshold did you use to remove genes with low expression?
- Did you include the batch in your differential expression analysis?
- Did you apply a correction for multiple testing when calculating the correlations?
## Choices I made and would defend

- I used log2(CPM + 1) because rlog is not available in PyDESeq2.
- I kept the batch-adjusted design because the batch can influence gene expression.
- I used Spearman correlation to compare my biomarker score with the authors' score.
- I used the same filtering as in Step 2 to stay consistent throughout my analysis.
- I compared both the significance and the direction of gene expression to evaluate how well I reproduced the authors' results.
