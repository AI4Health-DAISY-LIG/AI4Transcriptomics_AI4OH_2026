# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score




*How the paper computes the score, in your words, with the sentence you rely on:*

The authors used DESeq2 regularized log2 (rlog) transformation to normalize the expression of four DUX4 candidate biomarkers: LEUTX, KHDC1L, PRAMEF2 and TRIM43.

The FSHD score was calculated by summing the log2 expression differences of these four genes from their respective average expression levels in control samples.

The samples were then classified into four groups according to their biomarker expression: group 1 had the lowest expression, while group 4 had the highest expression.

Source: Wang et al. (2019), Materials and Methods, RNA-Seq analysis.

*What you could not apply as stated, and the substitute you chose:*

The paper used DESeq2 regularized log2 (rlog) transformation. PyDESeq2 0.5.4 does not provide the same rlog transformation used in the original analysis.

As a substitute, I used log2(CPM + 1). For each biomarker, I calculated the difference between its expression in each sample and its mean expression in the control samples. I then summed the four relative expression values to obtain the biomarker score.

This is an approximation of the original method and does not produce exactly the same numerical scale as DESeq2 rlog.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | GEO deposited groups: 10, 5, 13 and 6 | 10, 5, 13 and 6 | Yes |
| My score against the deposited score (Spearman) | Deposited GEO RNA-seq score | 0.991 (n=34) | Strong agreement |
| Biomarker expression in the controls | Most controls had zero reads for the candidate biomarkers; the few detected signals were below 0.1 RPKM | Control score: median = -0.01; minimum = -0.01; maximum = 0.06 | Consistent |
| STIR-positive biopsies that express DUX4 targets | 20/23 (87%) | 20/23 (87%) | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: 1.4 (SD 2.4); STIR-positive: 7.7 (SD 5.7) | MRI-normal: 0.304 (SD 0.777); STIR-positive: 3.667 (SD 3.977) | Different numerical scale |
| Score against STIR rating (Spearman) | 0.61 | 0.603 (n=34) | Very similar |
| Score against pathology score (Spearman) | 0.63 | 0.585 (n=32) | Similar |

The paper reports that 20 of the 23 STIR-positive biopsies (87%) showed DUX4-target gene expression, corresponding to groups 2–4. The authors also report that this proportion increases to 91% after excluding one sample with high T1 signal and increased fat content.

The paper reports a statistically significant difference between the mean RNA-seq scores of MRI-normal and STIR-positive muscles (P < 0.001). My analysis shows the same direction of difference, with a higher mean score in STIR-positive muscles. However, the numerical values differ because I used log2(CPM + 1) instead of the original DESeq2 rlog transformation.

*Correlations and multiple-testing correction:*

The paper reports 12 numerical correlation coefficients with associated P-values in its main text:

 T1 rating and DIXON fraction: rs = 0.65, P < 0.001.
 T1 score and pathology score: rs = 0.61, P < 0.001.
 T1 fat fraction and pathology score: rs = 0.58, P = 0.001.
 DIXON fat fraction and pathology in muscles with T1 score zero: rs = 0.35, P = 0.14.
 STIR score and pathology score: rs = 0.42, P = 0.017.
 Pathology score and RNA target expression: rs = 0.63, P < 0.001.
 T1 whole rating and RNA score: rs = 0.49, P = 0.005.
 T1 whole rating and RNA rank: rs = 0.47, P = 0.008.
 Fat fraction whole and RNA score: rs = 0.34, P = 0.06.
 Fat fraction whole and RNA rank: rs = 0.32, P = 0.08.
 STIR rating whole and RNA score: rs = 0.61, P < 0.001.
 STIR rating whole and RNA rank: rs = 0.63, P < 0.001.

The authors describe using Spearman rank correlation in the Biostatistical analysis section. However, they do not report applying a multiple-testing correction, such as Bonferroni or Benjamini–Hochberg, to these correlations. Therefore, a multiple-testing correction is not documented in the paper.




## Differential expression

Summarise what the paper reports: which comparisons, which method and software versions, which thresholds, which genes. Then the same items from your own `results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD muscle biopsies and 9 control biopsies (43 samples in total). FSHD biopsies were divided into four groups: G1 (10), G2 (5), G3 (13) and G4 (6). | 43 samples: 34 FSHD and 9 controls. I compared all FSHD samples with controls and each group (G1–G4) separately with controls. | Yes, sample numbers and group sizes agree. |
| Filtering | The paper describes RNA-seq processing and gene quantification using GENCODE v24. The exact low-count filtering threshold is not clearly specified in the reported Methods. | Genes were retained if they had at least 10 counts in at least 9 samples. The number of genes decreased from 27,506 to 19,258. All 43 samples were retained. | Partial agreement; the exact filtering threshold cannot be compared. |
| DE method and version | Differential expression was performed using DESeq2. The paper reports R 3.4 and Bioconductor 3.5; the exact DESeq2 package version is not specified in the Methods section. | PyDESeq2 0.5.4 was used with raw filtered counts. | Same DESeq2 methodology, but different software implementation. |
| Design and covariates | The paper compares FSHD groups with controls. The complete design formula and batch covariates are not clearly specified in the Methods section. | I used `~ batch + condition` for all FSHD vs Control and `~ batch + group` for group comparisons. I also ran models without batch adjustment. | Exact agreement cannot be established because the complete paper design formula is not specified. |
| DUX4 target genes that differ in group 3 | The paper reports differential expression of 47 out of 54 DUX4 candidate genes in group 3 compared with controls. | LEUTX, KHDC1L, PRAMEF2 and TRIM43 were all significantly upregulated (padj < 0.05). | Consistent for the four biomarkers examined, but the number of genes tested is different. |
| DUX4 target genes that differ in group 4 | The paper reports differential expression of all 54 DUX4 candidate genes in group 4 compared with controls. | LEUTX, KHDC1L, PRAMEF2 and TRIM43 were all significantly upregulated (padj < 0.05). | Consistent for the four biomarkers examined, but the number of genes tested is different. |
| Other genes the paper highlights, and their direction | Figures 4 and 5 highlight examples of genes with elevated expression across FSHD groups 2–4, including immune, inflammatory and extracellular-matrix-related genes. | All 18 genes examined were found and showed positive log2 fold changes in both G3 and G4. In G3, 15/18 were significant (padj < 0.05). In G4, all 18/18 were significant. | Direction agrees for all 18 genes. Statistical significance agrees more strongly in G4 than in G3. |

 *Additional details about my analysis*

For the batch-adjusted model, 19,258 genes were tested. I used an adjusted p-value threshold of 0.05.

 G3 vs Control: 1,890 significant genes (1,509 upregulated and 381 downregulated).
 G4 vs Control: 6,107 significant genes (3,657 upregulated and 2,450 downregulated).

All four DUX4 biomarkers were significantly upregulated in both G3 and G4.

*Methodological limitation*

The authors' groups were defined using DUX4 target-gene expression. Therefore, differences in DUX4 target genes between these groups and controls are not an independent validation of the grouping method. This should be considered when interpreting the results.

## What is missing to reproduce the paper



 *Stated in the paper but not matching the deposited data*

*Biopsy muscle types:* The paper states that all control biopsies were from quadriceps muscles, whereas FSHD biopsies came from different muscles, including quadriceps, gastrocnemius, anterior tibialis and hamstring. The GEO metadata contains tissue information, but the samples are not matched by muscle type between cases and controls. This limits direct comparisons.
 *RNA-seq preprocessing:* The paper describes a specific preprocessing pipeline using Trimmomatic 0.32, TopHat 2.1.0, Bowtie2 2.2.6 and GENCODE v24. My analysis starts from the deposited gene-count matrix rather than reproducing the complete read-processing pipeline.

 *Not stated in the paper, decided by me*

*Low-count filtering:* The paper does not clearly report the low-count filtering threshold used in my analysis. I retained genes with at least 10 counts in at least 9 samples. This reduced the number of genes from 27,506 to 19,258.
*Differential expression design:* The complete DESeq2 design formula and the use of batch as a covariate are not clearly specified in the paper. I chose to use `~ batch + condition` for the overall FSHD comparison and `~ batch + group` for group comparisons. I also ran models without batch adjustment to evaluate the effect of this choice.
*Software implementation:* The paper used DESeq2 in R, whereas I used PyDESeq2 0.5.4 in Python because this was the implementation available in my project environment.
*Tissue and other covariates:*Although tissue information is available in the GEO metadata, I did not include tissue type as a covariate in my final differential expression design. I also did not include age and gender in the final model.

 *Stated and matching, but I could not apply exactly*

*Regularized log transformation for the biomarker score:* The paper calculates the four-gene score using DESeq2 regularized log2 expression values, subtracting the control average for each gene and summing the four relative expression values. My Python implementation uses `log2(CPM + 1)` instead. This is a substitute, not an exact reproduction of the paper's transformation.
*Read alignment and gene-count generation:* The paper describes read alignment and gene-count generation using its specified tools and GENCODE v24 annotation. I did not repeat these steps because my analysis started from the deposited count matrix.
*GOSeq enrichment analysis:* The paper used GOSeq for downstream gene-set enrichment analysis. My current workflow focuses on differential expression using PyDESeq2 and does not reproduce the GOSeq enrichment analysis.

 *Summary*

The main limitations preventing an exact reproduction are the use of a different expression transformation for the biomarker score, the absence of a clearly reported differential-expression design formula and low-count filtering threshold, and the use of deposited counts instead of repeating the complete RNA-seq preprocessing pipeline. I documented my analytical choices and kept the batch-adjusted and unadjusted results separate rather than changing the analysis simply to match the published results.

## What the design allows the paper to claim



The paper compares 34 FSHD muscle biopsies with 9 control muscle biopsies. However, the two sets of biopsies differ in several characteristics other than disease status. These differences may influence gene expression and should be considered when interpreting the results.

 **Muscle type:** All 9 control biopsies were collected from quadriceps muscles, whereas the FSHD biopsies came from different muscle types: quadriceps (6), gastrocnemius (14), anterior tibialis (13) and hamstring (1). Tissue information is available in the GEO metadata, so muscle type could potentially be included as a covariate. However, the absence of controls from the other muscle types makes it difficult to separate the effect of muscle type from the effect of disease.

 **Sequencing batch:** The samples were processed in different batches. The batch distribution is not balanced between controls and FSHD samples. In particular, batches I and II contain no control samples. Batch information is available in GEO, so I included batch as a covariate in my adjusted models. However, because some batches contain only FSHD samples, the batch effect cannot be fully separated from the disease effect.

 **Age:** Age is available in the GEO metadata and could potentially be included as a covariate. However, the small number of control samples limits the reliability of adjustment for age.

 **Gender:** Gender information is available in the GEO metadata and could potentially be included as a covariate. I did not include it in my final differential expression models.

 **Sample size:** The study contains 34 FSHD samples but only 9 control samples. This imbalance cannot be corrected simply by adding a covariate. It may affect statistical power and the precision of the estimated differences.

 **Instrument and technical factors:** The GEO metadata also contains sequencing-related technical information, including instrument information. These factors could potentially influence gene expression measurements. However, I did not include instrument model in my final differential expression design.

Overall, the deposited metadata allows adjustment for some potential confounding factors, including batch, age, gender and muscle type. However, the small and unbalanced sample groups, together with the lack of controls from several muscle types and the incomplete overlap between batch and disease status, prevent complete adjustment for all possible confounding effects.

Therefore, the observed differences in gene expression are associated with FSHD status in this dataset, but they cannot all be attributed exclusively to the disease.

**How far my analysis supports one conclusion of the paper**

The paper concludes that the four-gene DUX4 biomarker score is associated with MRI evidence of muscle involvement, particularly STIR signal.

My analysis supports this conclusion. The correlation between my biomarker score and the deposited STIR rating was 0.603 (Spearman, n = 34), which is close to the value reported in the paper (0.61). In addition, 20 of the 23 STIR-positive FSHD biopsies (87%) showed DUX4 target expression according to the deposited groups.

However, this is a partial reproduction rather than an exact replication. I used log2(CPM + 1) as a substitute for the paper's DESeq2-based transformation, and the analysis relies on the deposited MRI measurements. Therefore, the results support an association but do not establish causality.




## What I would ask the authors



 **Muscle type:** Since all control biopsies were collected from the quadriceps, how did you account for differences in muscle type when comparing them with FSHD biopsies collected from several different muscles?

 **Batch effects:** Did you assess the potential impact of sequencing batch effects on differential gene expression, particularly because some batches did not contain control samples?

 **Biomarker score:** Why did you choose these four DUX4 target genes (LEUTX, KHDC1L, PRAMEF2, and TRIM43) for the biomarker score, and how reproducible is the score in an independent cohort?

## Choices I made and would defend



1. *Using the deposited count matrix:* I used the raw count matrix provided by GEO rather than repeating the complete RNA-seq preprocessing pipeline. This made the analysis reproducible from the available dataset and avoided introducing differences from a new read-alignment pipeline.

2. *Matching samples using GEO titles:* I matched the count-matrix columns to the metadata using sample titles because this successfully matched all 43 samples. Matching by the `char:sample_id` field did not match every sample.

3. *Low-count filtering:* I retained genes with at least 10 counts in at least 9 samples. This reduced the number of genes from 27,506 to 19,258 while keeping all 43 samples. I applied the same filtering rule consistently across the comparisons.

4. *Including sequencing batch in the primary DE model:* I used `~ batch + condition` for the overall FSHD comparison and `~ batch + group` for the group comparisons. I also ran models without batch adjustment to assess how sensitive the results were to this decision. I would defend reporting both because batch effects may influence gene expression, although the absence of controls in batches I and II means that batch and disease status cannot be completely separated.

5. *Using an adjusted p-value threshold:* I considered genes significant when their adjusted p-value was below 0.05. This accounts for multiple statistical tests across thousands of genes and provides a consistent criterion for all comparisons.

6. *Using log2(CPM + 1) for the biomarker score:* The paper used an rlog-based expression approach. I used log2(CPM + 1), with each biomarker's expression compared against its mean in control samples, because this provided a practical way to reproduce the score using the deposited count data and my analysis environment. I also compared my score with the deposited GEO score to evaluate how closely the results agreed.

7. *Keeping the analysis independent of the paper's expected results:* I did not change filtering thresholds or model settings simply to obtain results closer to the publication. I reported the differences between my results and the paper and considered possible explanations, including sample composition, batch effects, and methodological differences.