# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

The authors used four biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43). For each gene, they calculated the difference between its log2 expression in the sample and it mean expression in the controls. They then added the four differences to obtain one score per sample.

In the RNAseq analysis section, the authors explain that the score is based on the sum of the four biomarkers log2 differences from the control average.  "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."


What you could not apply as stated, and the substitute you chose: 

The authors used the rlog transformation from DESeq2. I used log2(CPM+1) because it was easier for me to understand and apply. The correlation with the deposited score was also very high (0.991)


| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |10, 5, 13, 6 |10, 5, 13, 6 ( groups from GEO)| yes|
| My score against the deposited score (Spearman) | |0.991 |close |
| Biomarker expression in the controls |very low or absent |same |yes |
| STIR-positive biopsies that express DUX4 targets |20/23 |20/23 |yes |
| Mean score in MRI-normal and in STIR-positive muscles |1.4 and 7.7 |0.30 and 3.67 |yes same trend|
| Score against STIR rating (Spearman) |0.61 |0.603 |yes |
| Score against pathology score (Spearman) |0.63 |0.585 |close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

I counted 12 correlations with a p-value in the main text. The authors did not mention any correction for multiple testing for these correlations.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

The authors compared each FSHD group with the controls using DESeq2 (R 3.4 and Bioconductor 3.5). In the supplementary tables, they used an adjusted p-value threshold of 0.05 and a log2 fold change threshold of 2 for the main lists of genes.

I used PyDESeq2 with an adjusted p-value threshold of 0.05. I performed the analysis with and without batch correction.


| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD and 9 controls | 34 FSHD and 9 controls | Yes |
| Filtering | Not described | At least 10 counts in 5 samples | Can't compare |
| DE method and version | DESeq2, R 3.4, Bioconductor 3.5 | PyDESeq2 0.5.4 | Similar |
| Design and covariates | Covariates not specified in the Methods | With and without batch correction | |
| DUX4 target genes that differ in group 3 | 47/54 | 45/54 | Partial |
| DUX4 target genes that differ in group 4 | 54/54 | 50/54 | Partial |
| Other genes the paper highlights, and their direction | PRG4, COMP, MARCO, TNMD, TNC upregulated in group 1 | All five significantly upregulated | Yes |

With my initial filter only 34 of the 54 DUX4 target genes were retained. I checked that the 20 missing genes were present in the raw data but removed by my filter. After changing the minimum from 9 to 5 samples I retained 50 of the 54 genes. All 50 were upregulated, with 45 significant in G3 and 50 in G4 !

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
Using the score and metadata from GEO I found slightly different correlations from the paper (0.555 vs 0.61 for STIR and 0.584 vs 0.63 for pathology). This could be due to differences in sample selection or missing data
- not stated anywhere, decided by me (say what you chose);
The gene filtering threshold was not clearly described in the paper so I kept genes with at least 10 counts in 5 samples.
- stated and matching, but I could not apply it (say why).
The authors used the rlog transformation, which is not available in PyDESeq2 so I used log2 CPM instead.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-There are several differences between FSHD patients and controls. FSHD patients are older on average and the proportions of males and females are different but I could not adjust for age and sex because of missing data in controls.

All control biopsies were taken from quadriceps while FSHD biopsies were taken from different muscles. Tissue composition can also be different, (proportions of muscle, fat and inflammatory cells). I could not directly adjust for these factors with the available metadata.

Controls are only present in batches 3 and 4 but I was able to include batch in my differential expression analysis.

These factors could also explain some differences

Then take one conclusion of the paper and say how far your analysis supports it.

The authors found that STIR positive muscles were more likely to express DUX4 target genes and I also found a higher biomarker score in STIR positive muscles (3.67 vs 0.30) with a positive correlation between my score and STIR (0.603).



## What I would ask the authors

Three questions at most.

Which gene filtering threshold did you use?

Did you consider batch correction or muscle type in your differential expression analysis?

Did you correct for multiple testing when calculating the correlations?

## Choices I made and would defend

-
I used log2 CPM instead of rlog to calculate the biomarker score.

I kept all 43 samples, including the two outliers.

I used the results with batch correction to compare my results with the paper.

I kept the gene filtering from step 2 because the smallest subgroup contains 5 samples

I selected the first five  upregulated genes from supplementary table S5 to check if I could also reproduce gene expression changes in group 1 beyond the DUX4 biomarkers.