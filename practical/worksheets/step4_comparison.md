# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

### Published method and reconstructed approach

Wang et al. (2019) constructed an FSHD-associated transcriptional score using four previously identified DUX4-responsive biomarkers: LEUTX, KHDC1L, PRAMEF2 and TRIM43. The authors used DESeq2 regularized logarithmic transformation (rlog) and hierarchical clustering to classify the FSHD biopsies into four groups with different levels of biomarker expression.

The methodological sentence on which my interpretation relies is:

> "Using DESeq2’s regularized log2 scaling [30] on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4."

Source: [Wang et al. (2019), Human Molecular Genetics, DOI: 10.1093/hmg/ddy364](https://doi.org/10.1093/hmg/ddy364), Materials and Methods.

The published composite score combines the relative expression of the four biomarkers using control samples as a reference.

I could not reproduce the original DESeq2 rlog transformation exactly using the available PyDESeq2 implementation. Therefore, I used the variance-stabilizing transformation (VST) implemented in PyDESeq2 version 0.5.4 as a documented approximation. I used median-ratio size-factor normalization and parametric dispersion fitting instead of the original local fitting approach.

The transformation was performed on the complete raw count matrix containing 27,506 genes and 43 biopsies, including 34 FSHD biopsies and nine controls. All four biomarkers were identified using their exact versioned Ensembl identifiers.

| Biomarker | Ensembl identifier |
|---|---|
| LEUTX | ENSG00000213921.6 |
| KHDC1L | ENSG00000256980.4 |
| PRAMEF2 | ENSG00000120952.4 |
| TRIM43 | ENSG00000144015.4 |

For each biomarker, I subtracted its mean VST expression across the nine control biopsies from its transformed expression in each biopsy. I then summed the four control-centered expression values to obtain the reconstructed composite score.

The calculation can be expressed as:

$$
R_{ig}=V_{ig}-\frac{1}{9}\sum_{j\in C}V_{jg}
$$

$$
S_i=\sum_{g\in B}R_{ig}
$$

where $V_{ig}$ is the variance-stabilized expression of biomarker $g$ in biopsy $i$, $C$ represents the nine control biopsies, and $B$ represents the four biomarkers.

I additionally calculated a minimum-shifted score:

$$
S_i^{*}=S_i-\min_k(S_k)
$$

The minimum centered score was approximately -0.322207, resulting in a constant shift of approximately 0.322207. This produced non-negative scores ranging from 0 to 24.055265.

The constant shift does not change sample rankings or Pearson and Spearman correlations.

For the operational biomarker-positivity analysis, a biopsy was classified as positive when at least one of the four biomarkers exceeded a control-relative VST expression threshold of 2. This threshold is not numerically equivalent to the original rlog-based criterion.

I retained the deposited RNA-seq group assignments rather than independently reconstructing the hierarchical clustering. Consequently, agreement in group membership reflects the use of deposited labels and is not an independent reproduction of the published clustering.

### Comparison with the published results

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | G1 = 10; G2 = 5; G3 = 13; G4 = 6 | G1 = 10; G2 = 5; G3 = 13; G4 = 6 | Yes, deposited labels retained; clustering not independently reproduced. |
| My score against the deposited score (Spearman) | Deposited RNA-seq score used as reference | Spearman rho = 0.995566, based on 34 paired FSHD biopsies | Very strong rank agreement, but not exact numerical equivalence. |
| Biomarker expression in the controls | Low or absent expression of the four DUX4-responsive biomarkers | None of the nine controls exceeded the operational relative VST threshold of 2 for any of the four biomarkers. | Qualitative agreement; low expression does not imply zero raw counts. |
| STIR-positive biopsies that express DUX4 targets | 20/23 (86.96%); 20/22 after excluding biopsy 32-0016 | Deposited-group definition: 20/23 (86.96%). Reconstructed threshold: 18/23 (78.26%). After excluding 32-0016: 20/22 and 18/22, respectively. | Exact agreement using deposited labels; partial agreement using the reconstructed threshold. |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: 1.4 +/- 2.4; STIR-positive: 7.7 +/- 5.7 | Deposited: 1.383 +/- 2.583 and 7.666 +/- 5.855. Reconstructed: 2.029 +/- 3.538 and 10.356 +/- 7.054. | Same direction and similar deposited means; reconstructed absolute scores differ. |
| Score against STIR rating (Spearman) | rho = 0.61, p < 0.001 | Deposited: rho = 0.555410. Reconstructed: rho = 0.576534, BH-adjusted p = 0.000861; n = 34. | Qualitative agreement; exact coefficient not reproduced. |
| Score against pathology score (Spearman) | rho = 0.63, p < 0.001 | Deposited: rho = 0.584203. Reconstructed: rho = 0.571121, BH-adjusted p = 0.000975; n = 32. | Qualitative agreement; exact coefficient not reproduced. |

### Quantitative agreement between reconstructed and deposited scores

The comparison was restricted to the 34 FSHD biopsies with available deposited scores. The nine controls were not included in the paired agreement analysis because deposited RNA-seq scores were unavailable for these biopsies.

| Agreement metric | Minimum-shifted score | Control-centered score |
|---|---:|---:|
| Number of paired biopsies | 34 | 34 |
| Spearman correlation | 0.995566 | 0.995566 |
| Pearson correlation | 0.994291 | 0.994291 |
| Concordance correlation coefficient | 0.921136 | 0.934659 |
| Mean absolute error | 2.120995 | 1.876333 |
| Root mean squared error | 2.607967 | 2.356624 |
| Mean signed difference (reconstructed minus deposited) | 2.097456 | 1.775248 |

The reconstructed score preserves the ranking of FSHD biopsies extremely well. However, the concordance coefficients and absolute error measurements demonstrate that the two score definitions are not interchangeable.

The minimum-shifted score was higher than the deposited score in 30 of the 34 paired biopsies. The mean signed difference increased from 0.262344 in Group 1 to 4.188471 in Group 4, suggesting score-dependent differences in scale.

The descriptive regression slope was 1.239293 rather than 1. This indicates that the reconstructed score tends to increase more rapidly than the deposited score.

These differences are consistent with methodological differences between the original rlog transformation and my VST approximation, although their individual contributions cannot be isolated from the available analysis.

I did not recalibrate the reconstructed score or optimize its threshold against the deposited results.

![Agreement between reconstructed and deposited biomarker scores](../results/step4_comparison/score_agreement/score_mine_vs_deposited.png)

*Figure: Comparison of reconstructed and deposited scores across the 34 paired FSHD biopsies.*

![Bland-Altman analysis of biomarker score agreement](../results/step4_comparison/score_agreement/score_bland_altman.png)

*Figure: Absolute score differences and descriptive limits of agreement. The presence of score-dependent differences limits the interpretation of constant agreement limits.*

### Biomarker expression across the deposited groups

| Group | Number of biopsies | Mean deposited score | Mean reconstructed shifted score | Reconstructed positive biopsies |
|---|---:|---:|---:|---:|
| Control | 9 | Not available | 0.322207 | 0 |
| G1 | 10 | 0.304796 | 0.567140 | 0 |
| G2 | 5 | 1.696504 | 2.794520 | 1 |
| G3 | 13 | 6.973762 | 9.902158 | 13 |
| G4 | 6 | 15.730700 | 19.919171 | 6 |

The reconstructed score increases across the four deposited expression groups, reproducing the broad expression pattern described in the publication.

However, because the deposited groups were originally defined using these same biomarkers, this agreement is not independent biological validation and should not be interpreted as evidence of chronological disease progression.

Across the 34 FSHD biopsies, the numbers exceeding the operational threshold were nine for LEUTX, 20 for KHDC1L, 15 for PRAMEF2 and 15 for TRIM43.

Using the deposited-group definition, 24/34 FSHD biopsies (70.59%) were biomarker-positive, compared with 20/34 (58.82%) using my reconstructed threshold.

![Relative expression of the four DUX4-responsive biomarkers](../results/step4_comparison/score_reconstruction/biomarker_relative_expression_heatmap.png)

*Figure: Control-relative variance-stabilized expression of the four biomarkers.*

![Reconstructed biomarker score by deposited group](../results/step4_comparison/score_reconstruction/score_by_group.png)

*Figure: Distribution of reconstructed biomarker scores across controls and the four deposited FSHD expression groups.*

### Association with MRI findings

The 34 FSHD biopsies were classified into three MRI categories:

- MRI-normal: 10 biopsies.
- STIR-positive: 23 biopsies.
- T1-positive but STIR-negative: one biopsy.

The T1-positive-only biopsy was excluded from the two-category MRI comparison but retained in the primary clinical correlation analysis where measurements were available.

The reconstructed mean score was 10.355947 in STIR-positive biopsies compared with 2.029109 in MRI-normal biopsies, corresponding to a mean difference of 8.326838 score units.

The Mann-Whitney U test comparing these two distributions produced a nominal p-value of 0.000747 and a BH-adjusted p-value of approximately 0.001230. The rank-biserial correlation was 0.752174.

For the deposited score, the corresponding BH-adjusted p-value was approximately 0.001230, with a rank-biserial correlation of 0.721739.

These results support higher DUX4-associated biomarker expression in STIR-positive biopsies. The Mann-Whitney U test assesses differences between distributions rather than specifically testing differences between arithmetic means.

The exact statistical procedure used for the published MRI group comparison was not established.

![Biomarker score by MRI category](../results/step4_comparison/clinical_associations/score_by_mri_category.png)

*Figure: Deposited and reconstructed biomarker score distributions in MRI-normal and STIR-positive biopsies.*

### Sensitivity to biopsy 32-0016

The publication discussed biopsy 32-0016 as an exception to the association between STIR positivity and elevated DUX4 biomarker expression.

This biopsy belonged to deposited Group 1 and had a STIR rating of 2, a T1 rating of 3, a fat fraction of 0.42758 and a deposited RNA-seq score of 0.51304. Its reconstructed minimum-shifted score was 1.161765, and it did not satisfy my reconstructed positivity criterion.

| Analysis | Deposited positivity | Reconstructed positivity |
|---|---:|---:|
| All STIR-positive biopsies | 20/23 (86.96%) | 18/23 (78.26%) |
| Without biopsy 32-0016 | 20/22 (90.91%) | 18/22 (81.82%) |

Temporarily excluding this biopsy increased the proportion of STIR-positive biopsies classified as biomarker-positive under both definitions.

Nevertheless, I retained biopsy 32-0016 in the primary analysis because the QC investigation did not establish a clear technical failure. Its exclusion was restricted to a documented sensitivity analysis.

![Biomarker positivity comparison](../results/step4_comparison/clinical_associations/biomarker_positivity_comparison.png)

*Figure: Biomarker positivity using deposited group assignments and the reconstructed operational threshold.*

### Clinical correlations and multiple-testing correction

I counted 12 explicitly reported Spearman correlation comparisons in the main article.

| Published comparison | Spearman rho | Reported p-value |
|---|---:|---:|
| T1 rating vs DIXON fat fraction | 0.65 | < 0.001 |
| T1 rating vs pathology score | 0.61 | < 0.001 |
| Fat fraction vs pathology score | 0.58 | 0.001 |
| Fat fraction vs pathology score in T1-normal biopsies | 0.35 | 0.14 |
| STIR rating vs pathology score | 0.42 | 0.017 |
| RNA-seq score vs pathology score | 0.63 | < 0.001 |
| T1 rating vs RNA-seq score | 0.49 | 0.005 |
| T1 rating vs RNA-seq rank | 0.47 | 0.008 |
| Fat fraction vs RNA-seq score | 0.34 | 0.06 |
| Fat fraction vs RNA-seq rank | 0.32 | 0.08 |
| STIR rating vs RNA-seq score | 0.61 | < 0.001 |
| STIR rating vs RNA-seq rank | 0.63 | < 0.001 |

Nine of these 12 comparisons were reported with nominal p-values below 0.05.

Supplementary Figure 7 additionally presents a correlation matrix involving nine variables, corresponding to 36 unique off-diagonal pairwise correlations. Some overlap with the comparisons reported in the main article. Therefore, the two counts should not simply be added to obtain the number of independent tests.

I did not identify an explicit multiple-testing correction for the reported clinical correlations in the publication. This does not establish that no correction was performed, but it means that the correction procedure and the complete family of tested hypotheses cannot be verified from the inspected documentation.

In my analysis, I evaluated six clinical variables against each of the two score definitions, producing a predefined family of 12 clinical correlations. I applied the Benjamini-Hochberg procedure to these 12 p-values.

| Clinical variable | Available pairs | Deposited score rho | Reconstructed score rho | Reconstructed BH-adjusted p |
|---|---:|---:|---:|---:|
| STIR rating | 34 | 0.555410 | 0.576534 | 0.000861 |
| T1 rating | 34 | 0.392307 | 0.397634 | 0.026092 |
| Pathology score | 32 | 0.584203 | 0.571121 | 0.000975 |
| Fat fraction | 34 | 0.225668 | 0.240826 | 0.185520 |
| Active pathology | 32 | 0.691076 | 0.686319 | 0.000087 |
| Inflammation | 32 | 0.670017 | 0.664523 | 0.000101 |

Ten of the 12 clinical correlations remained significant at BH-adjusted p < 0.05. The two fat-fraction correlations were not statistically significant.

The two MRI group-comparison tests were treated as a separate multiple-testing family. Sensitivity-analysis p-values were considered exploratory and nominal.

Missing clinical measurements were handled using pairwise complete observations without imputation. Pathology, active pathology and inflammation were available for 32 of the 34 FSHD biopsies.

The reconstructed correlations with STIR and pathology were positive and statistically significant after multiple-testing correction. This supports the principal clinical associations reported by Wang et al., although the exact published correlation coefficients were not reproduced.

Even the deposited score produced somewhat different correlation coefficients from those in the publication. This suggests that differences in transformation alone cannot explain all discrepancies. Differences in sample selection, variable definitions or missing-value handling may also contribute, but these explanations remain unverified.

![Comparison of clinical correlation coefficients](../results/step4_comparison/clinical_associations/clinical_correlation_comparison.png)

*Figure: Published, deposited and reconstructed Spearman correlation coefficients.*

### Interpretation and limitations

Overall, I achieved strong computational reproduction of the relative biomarker expression pattern and qualitative reproduction of the associations with MRI and pathology.

Exact numerical reproduction was not achieved. The reconstructed score differed systematically from the deposited score, and the reconstructed positivity criterion identified fewer positive biopsies.

The main limitations are the substitution of VST for rlog, the different dispersion-fitting approach, the use of deposited rather than independently reconstructed groups, incomplete knowledge of the original clinical analysis procedures, and missing clinical measurements.

The clinical correlations are unadjusted for potential confounders. Furthermore, biopsy-level independence has not been independently established.

These cross-sectional associations do not demonstrate that DUX4 expression causes MRI abnormalities or histopathological changes. They support an association between DUX4-responsive transcriptional activity and pathological characteristics in the studied biopsies.

### Reproducible computational evidence

**Score reconstruction**

- [Score reconstruction report](../results/step4_comparison/score_reconstruction/score_reconstruction_report.txt)
- [Biomarker identifier mapping](../results/step4_comparison/score_reconstruction/biomarker_mapping.csv)
- [Control reference expression](../results/step4_comparison/score_reconstruction/biomarker_control_reference.csv)
- [Reconstructed biomarker scores](../results/step4_comparison/score_reconstruction/biomarker_score.csv)
- [Score summaries by group](../results/step4_comparison/score_reconstruction/score_by_group.csv)
- [Biomarker threshold detection](../results/step4_comparison/score_reconstruction/biomarker_threshold_detection.csv)

**Quantitative score agreement**

- [Score agreement report](../results/step4_comparison/score_agreement/score_agreement_report.txt)
- [Agreement metrics](../results/step4_comparison/score_agreement/score_agreement_metrics.csv)
- [Paired score comparison](../results/step4_comparison/score_agreement/paired_score_comparison.csv)
- [Agreement by deposited group](../results/step4_comparison/score_agreement/score_agreement_by_group.csv)
- [Largest score discrepancies](../results/step4_comparison/score_agreement/largest_score_discrepancies.csv)
- [Score rank agreement figure](../results/step4_comparison/score_agreement/score_rank_agreement.png)
- [Group mean comparison figure](../results/step4_comparison/score_agreement/score_group_mean_comparison.png)

**Clinical associations**

- [Clinical association report](../results/step4_comparison/clinical_associations/clinical_association_report.txt)
- [Biomarker positivity results](../results/step4_comparison/clinical_associations/biomarker_positivity.csv)
- [Clinical correlation results](../results/step4_comparison/clinical_associations/clinical_correlations.csv)
- [Clinical variable availability](../results/step4_comparison/clinical_associations/clinical_variable_availability.csv)
- [MRI score summaries](../results/step4_comparison/clinical_associations/mri_score_summary.csv)
- [MRI group-comparison tests](../results/step4_comparison/clinical_associations/mri_group_comparison_tests.csv)
- [STIR outlier sensitivity analysis](../results/step4_comparison/clinical_associations/stir_outlier_sensitivity.csv)
- [Clinical correlation sensitivity analysis](../results/step4_comparison/clinical_associations/clinical_correlation_sensitivity.csv)
- [Score versus STIR rating](../results/step4_comparison/clinical_associations/score_vs_stir.png)
- [Score versus pathology](../results/step4_comparison/clinical_associations/score_vs_pathology.png)
- [Score versus T1 rating](../results/step4_comparison/clinical_associations/score_vs_t1.png)
- [Score versus fat fraction](../results/step4_comparison/clinical_associations/score_vs_fat_fraction.png)

## Differential expression

### Published differential expression analysis

Wang et al. (2019) investigated transcriptional differences between FSHD muscle biopsies and unaffected control muscle biopsies, including comparisons between each of the four RNA-seq expression groups and the controls.

The study included 34 FSHD biopsies with RNA-seq data and nine control biopsies. The four FSHD groups contained 10, five, 13 and six biopsies, respectively.

The published analysis used DESeq2 within R version 3.4 and Bioconductor version 3.5. The sequencing reads were processed using Trimmomatic version 0.32, aligned against the human hg38 reference genome, and quantified using GENCODE version 24 annotation.

The exact DESeq2 package version, numerical low-expression filtering rule and statistical design formula were not established from the inspected methods and supplementary documentation.

I extracted the published differential expression results from Supplementary Tables S4, S5, S6, S8 and S10. The significant gene lists in these workbooks satisfy both of the following criteria:

- Benjamini-Hochberg-adjusted p-value < 0.05.
- Absolute log2 fold change >= 2.

An absolute log2 fold change of 2 corresponds to a fourfold increase or decrease in expression, rather than a twofold change.

Source: [Wang et al. (2019), DOI: 10.1093/hmg/ddy364](https://doi.org/10.1093/hmg/ddy364).

### My differential expression analysis

I performed differential expression analysis using PyDESeq2 version 0.5.4 and the filtered raw count matrix generated during Step 2.

The original matrix contained 27,506 genes and 43 biopsies. I retained genes with at least 10 raw counts in at least nine biopsies, resulting in 19,258 retained genes (70.01%).

All 43 biopsies were retained in the primary analysis, including 34 FSHD biopsies and nine controls.

I evaluated four statistical design formulas:

| Analysis | Unadjusted model | Batch-adjusted model |
|---|---|---|
| Overall FSHD versus Control | `~ condition` | `~ batch + condition` |
| Expression groups versus Control | `~ group` | `~ batch + group` |

The four group-specific contrasts were obtained from a joint model containing the controls and all four FSHD expression groups.

All four design matrices were full rank. However, the distribution of disease conditions and expression groups across batches was imbalanced.

Controls occurred only in batches III and IV, whereas FSHD biopsies occurred in all four batches. Ten of the 34 FSHD biopsies belonged to batches without controls.

Consequently, I selected the batch-adjusted models as the primary analysis and retained the unadjusted models as a sensitivity analysis.

This decision was based on the experimental design and potential technical confounding, not on the number of significant genes or agreement with the published results.

For the primary differential expression analysis, I defined significance using an adjusted p-value below 0.05 without an additional fold-change threshold.

For direct comparison with the published supplementary gene lists, I additionally applied the published criterion of adjusted p-value below 0.05 and absolute log2 fold change of at least 2.

No log2 fold-change shrinkage was applied. Cook's distance filtering and independent filtering were enabled.

Age and sex could not be included in the primary model because these variables were unavailable for the controls. MRI and pathology measurements were also unavailable for controls and may represent consequences of disease-related processes rather than appropriate baseline adjustment variables.

### Summary comparison with the publication

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD and nine controls; G1 = 10, G2 = 5, G3 = 13, G4 = 6 | Same 43 biopsies and deposited group assignments | Yes for the overall cohort and group sizes; exact original contrast-specific modeling procedures remain unverified. |
| Filtering | Exact numerical low-expression filtering rule not established | At least 10 counts in at least nine biopsies; 19,258/27,506 genes retained | Cannot establish exact agreement. |
| DE method and version | DESeq2; R 3.4; Bioconductor 3.5; exact DESeq2 version not established | PyDESeq2 0.5.4 | Related negative-binomial modeling framework, but different software implementations. |
| Design and covariates | Exact design formula and batch adjustment not established | Primary: `~ batch + condition` and `~ batch + group`; sensitivity: `~ condition` and `~ group` | Exact agreement cannot be verified. |
| DUX4 target genes that differ in group 3 | 47/54 extended biomarkers significant and upregulated | 34/34 retained biomarkers significant and upregulated under the published criterion; 13 published significant biomarkers excluded by filtering | Complete recovery among retained published significant biomarkers; incomplete full-panel reproduction. |
| DUX4 target genes that differ in group 4 | 54/54 extended biomarkers significant and upregulated | 34/34 retained biomarkers significant and upregulated under the published criterion; 20 excluded by filtering | Complete recovery among retained biomarkers; incomplete full-panel reproduction. |
| Other genes the paper highlights, and their direction | Increased expression of selected immune, inflammatory, extracellular matrix and regeneration-associated genes, particularly in the two unusual Group 1 biopsies | COMP, CDKN1A, PLA2G2A and SAA1 were among the highlighted genes investigated. COMP, CDKN1A and PLA2G2A were significantly upregulated in my overall FSHD comparison. | Qualitative agreement for selected genes; the overall FSHD contrast is not equivalent to the published two-outlier comparison. |

### Primary differential expression results

Using the primary batch-adjusted models and an adjusted p-value threshold of 0.05, I obtained the following results:

| Comparison | Genes with available adjusted p-values | Significant genes | Upregulated | Downregulated |
|---|---:|---:|---:|---:|
| FSHD vs Control | 19,220 | 3,543 | 2,829 | 714 |
| G1 vs Control | 19,180 | 786 | 736 | 50 |
| G2 vs Control | 19,180 | 209 | 194 | 15 |
| G3 vs Control | 19,180 | 1,888 | 1,509 | 379 |
| G4 vs Control | 19,180 | 6,106 | 3,657 | 2,449 |

The largest number of significant genes was observed in Group 4, followed by Group 3, Group 1 and Group 2.

The results indicate substantial transcriptional heterogeneity across the deposited FSHD expression groups.

The number of significant genes is influenced by biological effect sizes, sample size, dispersion, statistical power and model specification. Therefore, these counts should not be interpreted as a direct quantitative measure of disease severity or chronological progression.

The following table compares the primary and sensitivity models:

| Comparison | Without batch | With batch | Shared significant genes | Jaccard similarity |
|---|---:|---:|---:|---:|
| FSHD vs Control | 6,557 | 3,543 | 3,498 | 0.529839 |
| G1 vs Control | 3,150 | 786 | 776 | 0.245570 |
| G2 vs Control | 366 | 209 | 179 | 0.452020 |
| G3 vs Control | 3,808 | 1,888 | 1,859 | 0.484493 |
| G4 vs Control | 9,615 | 6,106 | 5,912 | 0.602712 |

Batch adjustment reduced the total number of significant genes in every comparison. The greatest proportional reduction occurred in Group 1 (75.05%).

All genes that were significant in both models had concordant fold-change directions.

These results demonstrate sensitivity to statistical model specification. However, a gene losing significance after batch adjustment is not necessarily a false-positive finding in the unadjusted analysis.

### Restricted four-gene DUX4 biomarker panel

The four restricted biomarkers used to reconstruct the DUX4-associated expression score were retained by the primary filtering procedure.

The following table reports the primary batch-adjusted log2 fold changes and adjusted p-values.

| Comparison | Biomarker | log2FC | Adjusted p-value |
|---|---|---:|---:|
| FSHD vs Control | LEUTX | 4.736291 | 0.018582 |
| FSHD vs Control | KHDC1L | 5.886585 | 0.000338 |
| FSHD vs Control | PRAMEF2 | 6.737705 | 0.001075 |
| FSHD vs Control | TRIM43 | 5.621254 | 0.003034 |
| G1 vs Control | LEUTX | -0.610339 | 0.839354 |
| G1 vs Control | KHDC1L | -0.228025 | 0.929291 |
| G1 vs Control | PRAMEF2 | 0.529978 | 0.871707 |
| G1 vs Control | TRIM43 | 0.796225 | 0.742659 |
| G2 vs Control | LEUTX | -0.494135 | 0.948654 |
| G2 vs Control | KHDC1L | 4.060077 | 0.002519 |
| G2 vs Control | PRAMEF2 | 3.364062 | 0.265501 |
| G2 vs Control | TRIM43 | 2.326545 | 0.446283 |
| G3 vs Control | LEUTX | 4.718461 | 0.000582 |
| G3 vs Control | KHDC1L | 6.271800 | 5.319720e-10 |
| G3 vs Control | PRAMEF2 | 7.157978 | 5.104013e-6 |
| G3 vs Control | TRIM43 | 5.942371 | 7.851958e-6 |
| G4 vs Control | LEUTX | 8.043366 | 3.015619e-10 |
| G4 vs Control | KHDC1L | 8.486173 | 4.948590e-16 |
| G4 vs Control | PRAMEF2 | 9.517294 | 9.703725e-9 |
| G4 vs Control | TRIM43 | 8.756853 | 1.260800e-8 |

All four restricted biomarkers were significantly upregulated in the overall FSHD comparison and in Groups 3 and 4.

None was significant in Group 1, while KHDC1L was the only significant restricted biomarker in Group 2.

Across all 20 biomarker-contrast combinations, the batch-adjusted and unadjusted models agreed in both statistical significance classification and fold-change direction.

The broad expression pattern agrees with the published interpretation of Groups 1 and 2 as having relatively low DUX4-associated transcriptional activity and Groups 3 and 4 as having higher activity.

Nevertheless, the groups were originally defined using DUX4-responsive expression. Differential expression of these same biomarkers across the deposited groups is therefore not independent biological validation.

### Extraction of published supplementary results

To avoid selecting only published genes that agreed with my results, I developed a reproducible extraction procedure for the supplementary workbooks.

The extracted published results were:

| Supplementary table | Comparison | Published significant genes | Upregulated | Downregulated | Significant extended biomarkers |
|---|---|---:|---:|---:|---:|
| S4 | Two Group 1 outliers vs Control | 5,680 | 3,066 | 2,614 | 0/54 |
| S5 | Group 1 vs Control | 393 | 382 | 11 | 1/54 |
| S6 | Group 2 vs Control | 303 | 277 | 26 | 3/54 |
| S8 | Group 3 vs Control | 816 | 792 | 24 | 47/54 |
| S10 | Group 4 vs Control | 2,826 | 2,516 | 310 | 54/54 |

The extraction produced 10,018 published significant gene-contrast records across the five supplementary tables.

For direct comparison, I included all 4,338 records from Tables S5, S6, S8 and S10 in `paper/paper_claims.csv`.

These records represented 3,039 unique genes. Genes appearing in multiple contrasts were retained as separate gene-contrast records.

Table S4 was extracted and documented but excluded from the direct genome-wide recovery calculation because my primary Group 1 contrast was not equivalent to the published two-outlier-only contrast.

Original versioned Ensembl identifiers, published log2 fold changes and adjusted p-values were preserved. Missing adjusted p-values were retained as missing.

The source manifest records the supplementary filenames and SHA-256 checksums, supporting traceability of the extracted results.

### Extended 54-gene biomarker panel: impact of filtering

All 54 published extended biomarkers were present in the original raw count matrix using exact versioned Ensembl identifiers.

However, only 34 of these biomarkers survived the primary filtering procedure.

| Biomarker availability | Number | Percentage |
|---|---:|---:|
| Published extended biomarkers | 54 | 100.00% |
| Present in raw count matrix | 54 | 100.00% |
| Retained after filtering | 34 | 62.96% |
| Excluded by filtering | 20 | 37.04% |
| Absent from raw counts | 0 | 0.00% |

Removing Ensembl version suffixes did not increase the number of matches. Therefore, the missing biomarkers were attributable to low-expression filtering rather than identifier mismatches.

The excluded biomarkers were TRIM51, RFPL2, ALPPL2, ZNF280A, KLF17, TPRX1, TRIM49B, PRAMEF10, PRAMEF17, PRAMEF19, ZNF705G, C1DP2, RP11-432M8.9, TRIM51CP, RP11-432M8.11, KHDC1P1, TRIM53CP, DUXA, PRAMEF13 and PRAMEF18.

I investigated the sensitivity of extended biomarker retention to alternative count thresholds:

| Minimum raw count | Minimum number of biopsies | Retained biomarkers | Excluded biomarkers | Retention |
|---:|---:|---:|---:|---:|
| 5 | 9 | 48 | 6 | 88.89% |
| 10 | 9 | 34 | 20 | 62.96% |
| 20 | 9 | 25 | 29 | 46.30% |

Fourteen of the 20 biomarkers excluded by the primary filtering rule would have been retained using a threshold of at least five counts in at least nine biopsies.

However, I did not change the primary filtering rule after observing its effect on agreement with the publication.

The alternative thresholds were investigated to quantify preprocessing sensitivity rather than to maximize published result recovery.

![Extended biomarker filtering sensitivity](../results/step4_comparison/extended_biomarkers/biomarker_filtering_sensitivity.png)

*Figure: Retention of the published 54-gene biomarker panel under alternative low-expression filtering thresholds.*

### Biological characteristics of excluded biomarkers

All 20 excluded biomarkers had their highest mean raw count in Group 4.

Six of these biomarkers had at least 10 raw counts in every one of the six Group 4 biopsies.

For example:

| Biomarker | Mean raw count in controls | Mean raw count in G4 | G4 biopsies with at least 10 counts |
|---|---:|---:|---:|
| TRIM51 | 0.11 | 52.50 | 6/6 |
| RFPL2 | 0.11 | 45.00 | 6/6 |
| TRIM49B | 0.00 | 90.50 | 6/6 |
| PRAMEF17 | 0.00 | 86.83 | 5/6 |
| PRAMEF19 | 0.00 | 71.50 | 5/6 |
| DUXA | 0.89 | 44.17 | 4/6 |

Because Group 4 contained only six biopsies, a gene expressed predominantly in that group could fail the requirement of expression in at least nine biopsies, even when it was consistently expressed within Group 4.

This illustrates a limitation of applying a single global expression-prevalence filter to an experiment containing small, heterogeneous subgroups.

The raw count summaries are descriptive and have not been normalized for differences in library size. They do not independently establish differential expression.

Nevertheless, they demonstrate that low-expression filtering can remove potentially biologically informative genes with subgroup-specific expression patterns.

![Expression of excluded biomarkers](../results/step4_comparison/extended_biomarkers/excluded_biomarker_expression_heatmap.png)

*Figure: Descriptive expression patterns of the 20 extended biomarkers excluded by the primary filtering procedure.*

### Extended biomarker reproducibility

I compared the published and reconstructed extended biomarker results using the same significance and fold-change criteria: adjusted p-value below 0.05 and absolute log2 fold change of at least 2.

| Group | Published significant (full panel) | Published significant and retained | Published significant but excluded | My primary significant | Shared significant |
|---|---:|---:|---:|---:|---:|
| G1 | 1 | 1 | 0 | 0 | 0 |
| G2 | 3 | 3 | 0 | 5 | 3 |
| G3 | 47 | 34 | 13 | 34 | 34 |
| G4 | 54 | 34 | 20 | 34 | 34 |

All 34 retained biomarkers had available adjusted p-values in my four primary group comparisons.

The published biomarker tables contained missing adjusted p-values, particularly in Groups 1 and 2. Consequently, I distinguished biomarkers that could be evaluated in both analyses from biomarkers with unavailable published statistics.

| Group | Jointly evaluable biomarkers | Shared significant | Jaccard similarity within jointly evaluable set | Direction agreement among shared significant genes |
|---|---:|---:|---:|---:|
| G1 | 2 | 0 | 0.00 | Not applicable |
| G2 | 3 | 3 | 1.00 | 100% |
| G3 | 34 | 34 | 1.00 | 100% |
| G4 | 34 | 34 | 1.00 | 100% |

The Jaccard similarity was calculated only among jointly evaluable biomarkers. It must not be interpreted as agreement across the complete 54-gene panel.

For Group 2, my analysis identified five significant biomarkers, including all three published significant biomarkers. The two additional significant biomarkers were not jointly evaluable because their published adjusted p-values were unavailable.

For Group 3, I recovered all 34 retained published significant biomarkers, corresponding to 100% recovery among retained published significant biomarkers and 34/47 (72.34%) recovery across the full published significant set.

For Group 4, I recovered all 34 retained published significant biomarkers, corresponding to 100% recovery among retained biomarkers and 34/54 (62.96%) recovery across the full published panel.

All shared significant biomarkers had concordant fold-change directions.

These findings demonstrate that the incomplete full-panel recovery in Groups 3 and 4 is attributable to preprocessing exclusions rather than failure to reproduce the significant upregulation of retained biomarkers.

![Published and reconstructed extended biomarker counts](../results/step4_comparison/extended_biomarkers/published_vs_my_biomarker_counts.png)

*Figure: Comparison of published significant biomarkers, retained published significant biomarkers and reconstructed significant biomarkers.*

### Extended biomarker effect-size agreement

The primary batch-adjusted model produced strong positive correlations between published and reconstructed log2 fold changes across the retained biomarkers.

| Group | Pearson correlation | Spearman correlation |
|---|---:|---:|
| G1 | 0.984630 | 0.977214 |
| G2 | 0.995936 | 0.991672 |
| G3 | 0.979653 | 0.957830 |
| G4 | 0.975828 | 0.967914 |

These correlations were calculated using finite paired log2 fold-change estimates.

Strong effect-size agreement does not imply identical adjusted p-values or identical significance classifications.

![Extended biomarker fold-change agreement](../results/step4_comparison/extended_biomarkers/biomarker_fold_change_agreement.png)

*Figure: Agreement between published and reconstructed log2 fold changes for retained extended biomarkers.*

### Extended biomarker sensitivity to batch adjustment

| Group | Published significant | With batch | Without batch |
|---|---:|---:|---:|
| G1 | 1 | 0 | 1 |
| G2 | 3 | 5 | 6 |
| G3 | 47 | 34 | 34 |
| G4 | 54 | 34 | 34 |

The principal extended biomarker findings in Groups 3 and 4 were unchanged by batch adjustment.

The smaller differences in Groups 1 and 2 demonstrate that some significance classifications are sensitive to model specification.

The robust upregulation of retained extended biomarkers in Groups 3 and 4 supports the published transcriptional pattern, while the expression-derived group definitions limit independent biological interpretation.

### Other highlighted genes and the Group 1 outliers

The publication highlights genes associated with immune responses, inflammation, extracellular matrix remodeling and muscle regeneration.

Examples include complement-related genes such as C1QA, C1QB, C2, C3 and C7, as well as CCL18, CD44, CTLA4 and TIMP1.

The publication also highlights genes including CDKN1A, CIDEC, COL1A1, COL1A2, COL3A1, COMP, PLA2G2A, SAA1 and SFRP2.

Several of these findings concern increased expression in the two unusual Group 1 biopsies discussed in the publication.

In my overall batch-adjusted FSHD-versus-Control comparison, several extracellular matrix and tissue remodeling-associated genes were among the strongest significant results.

| Gene | My log2FC | My adjusted p-value | Direction |
|---|---:|---:|---|
| COMP | 7.698337 | 1.487584e-11 | Up |
| CDKN1A | 3.273520 | 3.043692e-9 | Up |
| PLA2G2A | 5.968945 | 9.262349e-8 | Up |
| PRG4 | 4.667968 | 9.262349e-8 | Up |
| TNC | 3.352875 | 1.146875e-7 | Up |
| TNMD | 5.114174 | 1.484868e-7 | Up |
| CTGF | 2.111337 | 2.549214e-6 | Up |

The upregulation of COMP, CDKN1A and PLA2G2A provides qualitative agreement with the published discussion of pathological transcriptional changes.

However, my overall FSHD-versus-Control comparison is not equivalent to the published two-outlier-versus-Control comparison. These observations therefore do not establish direct contrast-specific reproduction of Figures 4 and 5.

During Step 3, I investigated the sensitivity of the Group 1 comparison to the two unusual biopsies, 32-0016 and 01-0037.

Temporarily excluding these biopsies reduced the number of significant genes in the batch-adjusted Group 1 comparison from 786 to 19, a reduction of 97.58%.

Eighteen significant genes were shared between the original and reduced-sample analyses.

This demonstrates substantial sensitivity of Group 1 differential expression to these two biopsies. The result may reflect biological heterogeneity, changes in statistical power, normalization or dispersion estimation.

It does not establish that the original significant genes were false positives.

I retained both biopsies in the primary analysis because the QC investigation did not establish a clear technical failure.

### Genome-wide comparison of published differential expression claims

I constructed a comprehensive comparison using all 4,338 published significant gene-contrast records from Supplementary Tables S5, S6, S8 and S10.

A published claim was considered reproduced when:

1. Its exact versioned Ensembl identifier was retained in my filtered gene universe.
2. The corresponding reconstructed statistical results were available.
3. The reconstructed adjusted p-value was below 0.05.
4. The absolute reconstructed log2 fold change was at least 2.
5. The reconstructed fold-change direction agreed with the published direction.

The same definition was applied to the primary batch-adjusted model and the unadjusted sensitivity model.

I did not refit either model for this comparison.

### Retention of published claims after preprocessing

| Comparison | Published claims | Present in raw counts | Retained | Excluded by filtering | Retention |
|---|---:|---:|---:|---:|---:|
| G1 vs Control | 393 | 393 | 343 | 50 | 87.28% |
| G2 vs Control | 303 | 303 | 292 | 11 | 96.37% |
| G3 vs Control | 816 | 816 | 620 | 196 | 75.98% |
| G4 vs Control | 2,826 | 2,826 | 1,877 | 949 | 66.42% |
| Total | 4,338 | 4,338 | 3,132 | 1,206 | 72.20% |

All published gene identifiers were present in the original raw count matrix.

However, 1,206 published gene-contrast records (27.80%) were excluded by the primary low-expression filtering procedure.

Group 4 experienced the greatest proportional and absolute loss of published claims.

This finding demonstrates that preprocessing imposes an upper limit on the proportion of published results that can be recovered using a fixed filtered gene universe.

![Retention of published differential expression claims](../results/step4_comparison/genomewide_claims/published_claim_retention.png)

*Figure: Retention and exclusion of published gene-contrast records after primary filtering.*

### Definitions of recovery

I calculated three complementary reproducibility metrics.

**Full recovery**

$$
R_{\mathrm{full}}=\frac{N_{\mathrm{reproduced}}}{N_{\mathrm{published}}}\times100
$$

This measures recovery relative to all published claims and incorporates the effects of preprocessing and unavailable statistical results.

**Retained recovery**

$$
R_{\mathrm{retained}}=\frac{N_{\mathrm{reproduced}}}{N_{\mathrm{retained}}}\times100
$$

This measures recovery among claims whose genes survived preprocessing.

**Evaluable recovery**

$$
R_{\mathrm{evaluable}}=\frac{N_{\mathrm{reproduced}}}{N_{\mathrm{evaluable}}}\times100
$$

This measures recovery among retained claims for which the reconstructed statistics required for comparison were available.

The three denominators answer different reproducibility questions and should not be used interchangeably.

### Primary batch-adjusted model recovery

| Comparison | Published | Retained | Evaluable | Reproduced | Full recovery | Retained recovery | Evaluable recovery |
|---|---:|---:|---:|---:|---:|---:|---:|
| G1 vs Control | 393 | 343 | 331 | 147 | 37.40% | 42.86% | 44.41% |
| G2 vs Control | 303 | 292 | 274 | 108 | 35.64% | 36.99% | 39.42% |
| G3 vs Control | 816 | 620 | 592 | 342 | 41.91% | 55.16% | 57.77% |
| G4 vs Control | 2,826 | 1,877 | 1,837 | 1,476 | 52.23% | 78.64% | 80.35% |
| Total | 4,338 | 3,132 | 3,034 | 2,073 | 47.79% | 66.19% | 68.33% |

The primary model reproduced 2,073 published gene-contrast records.

Overall recovery was 47.79% relative to the complete published set, increasing to 66.19% among retained claims and 68.33% among evaluable claims.

Group 4 achieved the highest evaluable recovery (80.35%), whereas Group 2 achieved the lowest (39.42%).

### Classification of primary-model outcomes

| Outcome | Number of claims | Percentage of published claims |
|---|---:|---:|
| Reproduced | 2,073 | 47.79% |
| Excluded by filtering | 1,206 | 27.80% |
| Statistics unavailable | 98 | 2.26% |
| Statistical thresholds not met | 961 | 22.15% |
| Opposite direction among threshold-passing claims | 0 | 0.00% |
| Absent from raw counts | 0 | 0.00% |
| Total | 4,338 | 100.00% |

Unavailable statistical results were not classified as nonsignificant findings.

No evaluable published claim that satisfied both reconstructed statistical thresholds was classified as having the opposite direction.

This does not establish that every estimated fold change had the same sign, because direction classification was conditional on satisfying the statistical criteria.

![Primary-model claim classification](../results/step4_comparison/genomewide_claims/primary_claim_classification.png)

*Figure: Classification of published claims according to their reconstructed outcomes under the primary batch-adjusted model.*

### Unadjusted sensitivity model recovery

| Comparison | Published | Retained | Evaluable | Reproduced | Full recovery | Retained recovery | Evaluable recovery |
|---|---:|---:|---:|---:|---:|---:|---:|
| G1 vs Control | 393 | 343 | 340 | 334 | 84.99% | 97.38% | 98.24% |
| G2 vs Control | 303 | 292 | 290 | 164 | 54.13% | 56.16% | 56.55% |
| G3 vs Control | 816 | 620 | 616 | 601 | 73.65% | 96.94% | 97.56% |
| G4 vs Control | 2,826 | 1,877 | 1,869 | 1,829 | 64.72% | 97.44% | 97.86% |
| Total | 4,338 | 3,132 | 3,115 | 2,928 | 67.50% | 93.49% | 94.00% |

The unadjusted model reproduced 2,928 published claims, corresponding to 855 more recovered claims overall than the primary batch-adjusted model.

The unadjusted model achieved particularly high evaluable recovery in Groups 1, 3 and 4.

However, Group 2 remained less reproducible despite strong numerical agreement in log2 fold changes.

This indicates that agreement in estimated effect sizes and agreement in statistical significance represent different aspects of reproducibility.

![Published claim recovery by statistical model](../results/step4_comparison/genomewide_claims/published_claim_recovery.png)

*Figure: Number of published gene-contrast claims recovered by the primary and sensitivity models.*

![Comparison of recovery denominators](../results/step4_comparison/genomewide_claims/recovery_denominator_comparison.png)

*Figure: Full, retained and evaluable recovery percentages for the two statistical models.*

### Paired recovery transitions

To compare the two models directly, I classified every published claim according to whether it was recovered in both models, only one model, or neither model.

| Comparison | Both models | With batch only | Without batch only | Neither model |
|---|---:|---:|---:|---:|
| G1 vs Control | 146 | 1 | 188 | 58 |
| G2 vs Control | 100 | 8 | 64 | 131 |
| G3 vs Control | 340 | 2 | 261 | 213 |
| G4 vs Control | 1,463 | 13 | 366 | 984 |
| Total | 2,049 | 24 | 879 | 1,386 |

A total of 2,049 published claims were reproduced by both models.

An additional 879 were recovered only by the unadjusted model, while 24 were recovered only by the batch-adjusted model.

The net difference in recovery was therefore 855 claims.

These results show that batch adjustment does not simply remove published findings: it can also change the estimated effects and statistical evidence in ways that permit recovery of some additional claims.

### Genome-wide numerical fold-change agreement

I compared published and reconstructed log2 fold changes for retained claims with finite paired estimates.

| Comparison | Paired estimates | Pearson with batch | Pearson without batch | Spearman with batch | Spearman without batch |
|---|---:|---:|---:|---:|---:|
| G1 vs Control | 343 | 0.870808 | 0.902711 | 0.794899 | 0.940965 |
| G2 vs Control | 292 | 0.958345 | 0.999930 | 0.870213 | 0.998783 |
| G3 vs Control | 620 | 0.922275 | 0.964578 | 0.811238 | 0.950104 |
| G4 vs Control | 1,877 | 0.977214 | 0.999523 | 0.888884 | 0.999115 |
| Overall | 3,132 | 0.963530 | 0.992627 | 0.852330 | 0.983587 |

The overall Pearson correlation was 0.963530 for the primary model and 0.992627 for the unadjusted model.

The overall Spearman correlation increased from 0.852330 to 0.983587 when batch adjustment was omitted.

| Agreement metric | With batch | Without batch |
|---|---:|---:|
| Mean absolute log2FC error | 0.407977 | 0.049077 |
| Median signed log2FC difference | -0.119304 | -0.001191 |
| Finite paired estimates | 3,132 | 3,132 |

The unadjusted model reduced the overall mean absolute log2 fold-change error by approximately 87.97%.

The particularly strong numerical agreement for Groups 2 and 4 suggests that the unadjusted model more closely approximates aspects of the published effect-size estimation procedure.

Nevertheless, this observation does not establish that the authors used an unadjusted design formula. Their exact statistical design and contrast-fitting procedure remain unverified.

![Fold-change agreement with batch adjustment](../results/step4_comparison/genomewide_claims/fold_change_agreement_with_batch.png)

*Figure: Published versus reconstructed log2 fold changes under the primary batch-adjusted model.*

![Fold-change agreement without batch adjustment](../results/step4_comparison/genomewide_claims/fold_change_agreement_without_batch.png)

*Figure: Published versus reconstructed log2 fold changes under the unadjusted sensitivity model.*

The published gene lists contain only selected significant results. Therefore, these correlations characterize agreement within the published significant gene set rather than agreement across the entire transcriptome.

Furthermore, the pooled analysis contains repeated genes across different contrasts. These gene-contrast records should not be interpreted as independent observations.

### Overall interpretation of differential expression reproducibility

My analysis reproduced several important features of the published differential expression results.

First, the four restricted biomarkers showed the expected expression patterns, with significant upregulation in Groups 3 and 4.

Second, all 34 retained extended biomarkers were significantly upregulated in Groups 3 and 4 under both statistical models.

Third, the reconstructed genome-wide fold-change estimates showed strong agreement with published values, particularly under the unadjusted sensitivity model.

However, complete reproduction was not achieved.

The primary filtering procedure excluded 20 of the 54 extended biomarkers and 1,206 of the 4,338 published significant gene-contrast records.

Statistical model specification also substantially influenced recovery. The primary batch-adjusted model recovered 68.33% of evaluable published claims, whereas the unadjusted model recovered 94.00%.

I retained the batch-adjusted model as primary because batch imbalance was identified before evaluating agreement with the publication.

Greater agreement with published findings is not sufficient justification for selecting a statistical model when potential confounding is present.

The published significant gene lists do not provide a complete set of significance classifications for all genes. Consequently, I did not assume that unreported genes were nonsignificant and did not calculate genome-wide specificity, false-positive rates or Jaccard similarity against incomplete published lists.

Overall, the results support strong qualitative biological agreement and substantial numerical reproducibility, while demonstrating that preprocessing, statistical design and incomplete methodological documentation prevent an exact reproduction of the published analysis.

### Reproducible computational evidence

**Step 3 differential expression analysis**

- [Step 3 worksheet](step3_de.md)
- [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Unadjusted differential expression summary](../results/step3_de/final_summary/unadjusted_de_summary.csv)
- [Primary FSHD versus Control results](../results/step3_de/with_batch/de_FSHD_vs_Control.csv)
- [Primary Group 1 results](../results/step3_de/with_batch/de_G1_vs_Control.csv)
- [Primary Group 2 results](../results/step3_de/with_batch/de_G2_vs_Control.csv)
- [Primary Group 3 results](../results/step3_de/with_batch/de_G3_vs_Control.csv)
- [Primary Group 4 results](../results/step3_de/with_batch/de_G4_vs_Control.csv)
- [Differential expression script](../scripts/step3_differential_expression.py)
- [Statistical model comparison script](../scripts/step3_compare_models.py)
- [Restricted biomarker analysis script](../scripts/step3_biomarker_analysis.py)
- [Group 1 outlier sensitivity script](../scripts/step3_outlier_sensitivity.py)

**Published supplementary result extraction**

- [Supplementary extraction script](../scripts/step4_extract_paper_claims.py)
- [Published claim database](../paper/paper_claims.csv)
- [Published supplementary extraction report](../results/step4_comparison/paper_extraction/paper_extraction_report.txt)
- [Published differential expression summary](../results/step4_comparison/paper_extraction/published_de_summary.csv)
- [Published 54-gene biomarker panel](../results/step4_comparison/paper_extraction/published_54_gene_panel.csv)
- [Published extended biomarker statistics](../results/step4_comparison/paper_extraction/published_extended_biomarkers.csv)
- [Published restricted biomarker statistics](../results/step4_comparison/paper_extraction/published_four_biomarkers.csv)
- [Supplementary source manifest](../results/step4_comparison/paper_extraction/supplementary_source_manifest.csv)

**Extended biomarker comparison**

- [Extended biomarker comparison script](../scripts/step4_compare_extended_biomarkers.py)
- [Extended biomarker comparison report](../results/step4_comparison/extended_biomarkers/extended_biomarker_comparison_report.txt)
- [Biomarker retention](../results/step4_comparison/extended_biomarkers/biomarker_retention.csv)
- [Excluded biomarkers](../results/step4_comparison/extended_biomarkers/excluded_biomarkers.csv)
- [Filtering sensitivity](../results/step4_comparison/extended_biomarkers/filtering_sensitivity.csv)
- [Excluded biomarker mean counts by group](../results/step4_comparison/extended_biomarkers/excluded_mean_counts_by_group.csv)
- [Excluded biomarker expression prevalence](../results/step4_comparison/extended_biomarkers/excluded_prevalence_by_group.csv)
- [Primary biomarker comparison](../results/step4_comparison/extended_biomarkers/primary_biomarker_comparison.csv)
- [Extended biomarker comparison summary](../results/step4_comparison/extended_biomarkers/extended_biomarker_comparison_summary.csv)
- [Gene-level biomarker comparison](../results/step4_comparison/extended_biomarkers/extended_biomarker_gene_comparison.csv)
- [Biomarker significance overlap figure](../results/step4_comparison/extended_biomarkers/biomarker_significance_overlap.png)

**Genome-wide reproducibility comparison**

- [Genome-wide comparison script](../scripts/step4_compare_genomewide_claims.py)
- [Genome-wide comparison report](../results/step4_comparison/genomewide_claims/genomewide_comparison_report.txt)
- [Published claim retention](../results/step4_comparison/genomewide_claims/published_claim_retention.csv)
- [Contrast-specific comparison summary](../results/step4_comparison/genomewide_claims/genomewide_comparison_summary.csv)
- [Overall recovery summary](../results/step4_comparison/genomewide_claims/overall_recovery_summary.csv)
- [All gene-level model comparisons](../results/step4_comparison/genomewide_claims/all_claim_model_comparisons.csv)
- [Paired model claim comparison](../results/step4_comparison/genomewide_claims/paired_model_claim_comparison.csv)
- [Model recovery transitions](../results/step4_comparison/genomewide_claims/model_recovery_transitions.csv)
- [Model status transitions](../results/step4_comparison/genomewide_claims/model_status_transitions.csv)

## What is missing to reproduce the paper

Despite the availability of the publication, GEO dataset GSE115650 and supplementary tables, several discrepancies and methodological uncertainties prevented exact computational reproduction of the published results.

I classified these limitations according to the three categories requested in the worksheet.

### Category 1 — Stated in the paper but not matching the deposited data

#### 1.1. Published clinical correlation coefficients

Several clinical correlation coefficients reported in the publication could not be reproduced exactly, even when I used the deposited RNA-seq score rather than my reconstructed score.

| Clinical association | Published Spearman rho | Recalculated using deposited score | Difference |
|---|---:|---:|---:|
| RNA-seq score vs STIR rating | 0.610000 | 0.555410 | -0.054590 |
| RNA-seq score vs pathology score | 0.630000 | 0.584203 | -0.045797 |
| RNA-seq score vs T1 rating | 0.490000 | 0.392307 | -0.097693 |
| RNA-seq score vs fat fraction | 0.340000 | 0.225668 | -0.114332 |

The recalculated correlations preserved the positive directions reported in the publication, but their magnitudes differed.

Because these discrepancies were observed using the deposited score itself, they cannot be attributed exclusively to my substitution of VST for rlog.

Possible explanations include differences in clinical variable definitions, sample selection, missing-value handling or the precision of deposited measurements. However, the available evidence does not establish which explanation is correct.

These are discrepancies between published statistics and statistics recalculated from the deposited data under my documented analysis procedure. They do not establish that the deposited measurements or the published results are incorrect.

#### 1.2. MRI subgroup descriptive statistics

The publication reports a mean RNA-seq score of approximately 1.4 +/- 2.4 in MRI-normal muscles and 7.7 +/- 5.7 in STIR-positive muscles.

Using the deposited scores, I obtained:

| MRI category | Published mean +/- SD | Recalculated mean +/- SD | Number of biopsies |
|---|---|---|---:|
| MRI-normal | 1.4 +/- 2.4 | 1.383412 +/- 2.583190 | 10 |
| STIR-positive | 7.7 +/- 5.7 | 7.666025 +/- 5.854940 | 23 |

The means agree closely after rounding, but the standard deviations are not reproduced exactly.

The precise reason for these differences remains unresolved.

#### 1.3. Results that do match the deposited data

Not all published results showed discrepancies.

I verified agreement for the following:

- The number of FSHD biopsies with RNA-seq data: 34.
- The number of control biopsies: nine.
- The four deposited expression group sizes: 10, five, 13 and six.
- The number of STIR-positive biopsies: 23.
- The number of STIR-positive biopsies classified as biomarker-positive using deposited group assignments: 20/23.
- The corresponding proportion after excluding biopsy 32-0016: 20/22.

All 54 extended biomarkers and all 4,338 comparable published gene-contrast records were represented in the raw count matrix using exact versioned Ensembl identifiers.

Therefore, the subsequent loss of published biomarkers and differential expression claims was caused by my filtering procedure rather than absence from the deposited raw count matrix.

**Supporting evidence:**

- [Clinical association report](../results/step4_comparison/clinical_associations/clinical_association_report.txt)
- [Clinical correlation results](../results/step4_comparison/clinical_associations/clinical_correlations.csv)
- [MRI score summaries](../results/step4_comparison/clinical_associations/mri_score_summary.csv)
- [STIR outlier sensitivity analysis](../results/step4_comparison/clinical_associations/stir_outlier_sensitivity.csv)
- [Published claim retention](../results/step4_comparison/genomewide_claims/published_claim_retention.csv)

### Category 2 — Not stated in the inspected documentation; decided by me

The following analytical details were not established sufficiently precisely from the publication and supplementary materials to permit exact reproduction.

The absence of an identified specification does not prove that the information was never recorded elsewhere.

#### 2.1. Numerical low-expression filtering rule

I did not identify an explicit numerical low-expression filtering threshold in the inspected published RNA-seq methods.

I therefore selected a primary threshold of at least 10 raw counts in at least nine biopsies.

This retained 19,258 of the original 27,506 genes (70.01%).

I also investigated alternative minimum count thresholds of five and 20 while retaining the same minimum sample prevalence.

The selected filtering rule had a substantial effect on reproducibility:

- Only 34 of the 54 extended DUX4 biomarkers were retained.
- Only 3,132 of the 4,338 comparable published significant gene-contrast records were retained.
- Twenty extended biomarkers and 1,206 published gene-contrast records were excluded.

I retained the original filtering decision rather than modifying it retrospectively to maximize agreement with the publication.

The filtering sensitivity analysis nevertheless demonstrates that a global prevalence requirement can remove genes expressed predominantly in small biological subgroups.

#### 2.2. Exact differential expression design formula

The publication identifies DESeq2 as the differential expression method, but I could not establish the exact design formula or whether sequencing batch was included as a covariate.

I evaluated both unadjusted and batch-adjusted models.

My primary design formulas were:

- Overall disease comparison: `~ batch + condition`.
- Group-specific comparisons: `~ batch + group`.

The corresponding sensitivity models were:

- Overall disease comparison: `~ condition`.
- Group-specific comparisons: `~ group`.

I selected batch adjustment because the deposited metadata showed partial confounding between batch and disease condition. All controls occurred in batches III and IV, whereas FSHD biopsies occurred in all four batches.

The choice of design substantially affected published result recovery.

| Reproducibility metric | With batch | Without batch |
|---|---:|---:|
| Reproduced published claims | 2,073 | 2,928 |
| Full recovery | 47.79% | 67.50% |
| Evaluable recovery | 68.33% | 94.00% |
| Pearson correlation of paired log2 fold changes | 0.963530 | 0.992627 |
| Mean absolute log2 fold-change error | 0.407977 | 0.049077 |

The stronger agreement of the unadjusted model suggests that it may more closely approximate aspects of the published analysis.

However, numerical agreement alone cannot establish the authors' original design formula.

#### 2.3. Exact differential expression fitting and testing settings

The publication reports R version 3.4 and Bioconductor version 3.5, but I could not establish the exact DESeq2 package version and all relevant fitting and testing parameters.

Unresolved details include the original contrast-fitting strategy, dispersion estimation settings, outlier replacement settings and whether fold-change shrinkage was applied.

I used PyDESeq2 version 0.5.4 with documented model formulas, median-ratio normalization, Cook's distance handling and independent filtering.

No log2 fold-change shrinkage was applied.

These settings may contribute to differences in estimated effect sizes, standard errors and adjusted p-values.

For example, the unadjusted Group 2 comparison achieved a Pearson fold-change correlation of 0.999930 but recovered only 56.55% of evaluable published claims.

This demonstrates that nearly identical estimated fold changes do not guarantee identical statistical significance.

#### 2.4. Clinical correlation sample selection and missing-value handling

The exact sample inclusion rules and missing-value handling procedures for every published clinical correlation were not established.

I used pairwise complete observations without imputing missing clinical measurements.

STIR rating, T1 rating and fat fraction were available for all 34 FSHD biopsies. Pathology score, active pathology and inflammation were available for 32 biopsies.

I retained all available observations in the primary correlation analyses and investigated selected exclusions separately as sensitivity analyses.

#### 2.5. Multiple-testing correction for clinical associations

I counted 12 explicitly reported Spearman correlation comparisons in the main article.

Supplementary Figure 7 additionally presents a matrix of nine variables, corresponding to 36 unique pairwise correlations, some of which overlap with the main article.

I did not identify an explicit multiple-testing correction procedure for the published clinical correlations.

The complete family of hypotheses considered by the authors could therefore not be established.

In my analysis, I applied Benjamini-Hochberg correction across 12 clinical correlations, consisting of six clinical variables evaluated against two score definitions.

I treated the two MRI group-comparison tests as a separate correction family.

Ten of the 12 primary clinical correlations remained significant after correction.

#### 2.6. PCA preprocessing and feature selection

The complete preprocessing settings required to reproduce the published PCA exactly were not established.

I therefore documented my own exploratory procedure using log2(CPM + 1) expression values and the 2,000 most variable retained genes.

I also evaluated alternative feature counts of 500, 1,000 and 5,000 genes.

The selected PCA explained approximately 63.86% of the variance on PC1 and 11.17% on PC2, corresponding to 75.03% combined.

The analysis reproduced broad features of the published expression heterogeneity, including two unusual Group 1 biopsies, but exact numerical reproduction of the published PCA coordinates was not established.

#### 2.7. Sample exclusion criteria

I could not establish a complete objective exclusion rule for all potentially unusual biopsies.

I retained all 43 biopsies in the primary analyses because the available QC evidence did not demonstrate a clear technical failure.

I investigated biopsies 32-0016 and 01-0037 separately through sensitivity analysis.

Removing both biopsies reduced the number of significant genes in the primary Group 1 comparison from 786 to 19.

This demonstrates substantial sensitivity to sample composition, but it does not establish that either biopsy should be excluded from the primary analysis.

**Supporting evidence:**

- [Step 2 QC worksheet](step2_qc.md)
- [Step 3 differential expression worksheet](step3_de.md)
- [Filtering sensitivity results](../results/step2_qc/filtering_sensitivity.csv)
- [Extended biomarker filtering sensitivity](../results/step4_comparison/extended_biomarkers/filtering_sensitivity.csv)
- [Genome-wide comparison report](../results/step4_comparison/genomewide_claims/genomewide_comparison_report.txt)
- [Overall recovery summary](../results/step4_comparison/genomewide_claims/overall_recovery_summary.csv)
- [Clinical association report](../results/step4_comparison/clinical_associations/clinical_association_report.txt)

### Category 3 — Stated and matching, but I could not apply it exactly

#### 3.1. Original DESeq2 regularized logarithmic transformation

The publication describes a regularized logarithmic transformation (rlog) of biomarker expression.

The four required biomarkers and the underlying count data were available in the deposited dataset.

However, the PyDESeq2 implementation used in my computational workflow did not provide an equivalent implementation of the original rlog procedure.

I therefore substituted a parametric variance-stabilizing transformation (VST), followed by control-relative expression calculation and summation of the four biomarkers.

The reconstructed score achieved a Spearman correlation of 0.995566 with the deposited score.

Nevertheless, the minimum-shifted score had a mean absolute error of 2.120995 and a mean signed difference of +2.097456.

Thus, the substitute preserved sample ordering extremely well but did not reproduce the original numerical scale exactly.

#### 3.2. Original local fitting approach

The published transformation procedure used a local fitting approach, whereas my reconstruction used the parametric fitting procedure available in the selected PyDESeq2 workflow.

I documented this substitution rather than treating the two approaches as mathematically identical.

Differences in transformation and fitting may contribute to the observed score discrepancies, but their individual effects were not isolated.

#### 3.3. Original DESeq2 software environment

The published analysis used the R/Bioconductor implementation of DESeq2.

The assignment workflow used PyDESeq2, which implements a related negative-binomial differential expression framework in Python.

Although the same underlying count data and gene identifiers were available, I did not reconstruct the original R 3.4 and Bioconductor 3.5 computational environment.

Differences between software versions and implementations may influence normalization, dispersion estimation, outlier handling and statistical testing.

Consequently, my results represent an alternative implementation of the published analytical approach rather than an exact rerun of the original software environment.

#### 3.4. Original hierarchical clustering of FSHD biopsies

The publication describes hierarchical clustering of DUX4-responsive biomarker expression to define four expression groups.

The deposited metadata contained the corresponding group assignments for all 34 FSHD biopsies.

However, I did not independently reconstruct the original clustering using the exact rlog-transformed expression matrix and clustering parameters.

Instead, I retained the deposited group assignments for subsequent comparisons.

Therefore, the agreement in group sizes is exact by construction and should not be interpreted as independent reproduction of the original clustering procedure.

#### 3.5. Original sequencing read processing

The publication describes sequencing read preprocessing using Trimmomatic version 0.32, alignment against hg38 and gene quantification using GENCODE version 24 annotation.

The deposited gene-level count matrix and corresponding gene identifiers were available.

My analysis started from the deposited counts rather than repeating the complete sequencing read processing pipeline.

I did not independently verify the original read-level quality control, alignment or gene quantification results.

This limits my ability to assess reproducibility of the upstream bioinformatics pipeline.

#### 3.6. Published experimental measurements beyond RNA-seq

The publication also reports MRI measurements, histopathological assessments and protein-level immunostaining findings.

Deposited clinical metadata permitted computational analysis of several MRI and pathology associations.

However, I did not independently repeat the MRI acquisition, histopathological scoring or protein immunostaining experiments.

Consequently, the transcriptomic results cannot be interpreted as independent experimental validation of the published protein-level findings.

**Supporting evidence:**

- [Score reconstruction report](../results/step4_comparison/score_reconstruction/score_reconstruction_report.txt)
- [Score agreement report](../results/step4_comparison/score_agreement/score_agreement_report.txt)
- [Score agreement metrics](../results/step4_comparison/score_agreement/score_agreement_metrics.csv)
- [Published supplementary source manifest](../results/step4_comparison/paper_extraction/supplementary_source_manifest.csv)

### Summary of reproducibility limitations

| Missing or unresolved element | Category | My response | Main consequence |
|---|---|---|---|
| Exact published clinical correlations | 1 | Recalculated using deposited and reconstructed scores | Direction reproduced; exact coefficients differ |
| MRI subgroup standard deviations | 1 | Recalculated descriptive statistics | Means agree closely; SDs differ |
| Numerical low-expression filtering rule | 2 | At least 10 counts in at least nine biopsies | Exclusion of published biomarkers and DE claims |
| Exact statistical design formula | 2 | Batch-adjusted primary and unadjusted sensitivity models | Substantial differences in claim recovery |
| Exact DESeq2 fitting and testing settings | 2 | Documented PyDESeq2 configuration | Possible differences in statistical significance |
| Clinical missing-value handling | 2 | Pairwise complete observations | Potential differences in correlation estimates |
| Clinical multiple-testing correction | 2 | Benjamini-Hochberg correction | Explicit control of multiple-testing burden |
| Complete PCA preprocessing settings | 2 | Documented transformation and feature selection | Qualitative rather than exact numerical reproduction |
| Objective sample exclusion criteria | 2 | Retain all biopsies; investigate sensitivity | Transparent assessment of unusual samples |
| Original rlog transformation | 3 | Substitute VST | Strong rank agreement but numerical score differences |
| Original local fitting | 3 | Parametric fitting | Transformation not numerically equivalent |
| Original R/DESeq2 environment | 3 | PyDESeq2 0.5.4 | Alternative software implementation |
| Original hierarchical clustering | 3 | Retain deposited groups | Group assignment not independently reproduced |
| Upstream sequencing processing | 3 | Start from deposited raw counts | Read-level reproducibility not assessed |
| Original clinical and protein experiments | 3 | Analyze available deposited measurements | No independent experimental validation |

### Overall assessment

The publication and its supplementary data provide substantial information for computational reproducibility. The deposited count matrix, clinical metadata, biomarker identifiers and supplementary differential expression tables enabled a detailed quantitative comparison.

However, exact reproduction requires more than access to the underlying data.

The original computational environment, executable analysis scripts, precise preprocessing rules, statistical design formulas, contrast definitions and complete clinical analysis procedures are also necessary.

My results demonstrate that different reasonable analytical choices can preserve the principal biological findings while producing substantially different numerical results and statistical significance classifications.

I therefore distinguish between reproduction of biological patterns, numerical agreement and exact computational reproduction.

The principal DUX4-associated expression patterns were reproduced strongly among retained biomarkers. Nevertheless, exact computational reproduction was limited by preprocessing decisions, software differences and incomplete methodological specifications.

I documented these limitations rather than modifying my analysis retrospectively to maximize agreement with the published results.

## What the design allows the paper to claim

### Study design and interpretation

Wang et al. (2019) compared muscle biopsies from individuals with facioscapulohumeral muscular dystrophy (FSHD) with unaffected control muscle biopsies.

The transcriptomic dataset contained 34 FSHD biopsies and nine control biopsies.

This is an observational comparison rather than a randomized experimental intervention. Consequently, differences in gene expression may reflect disease-associated biological processes, technical variation, differences in participant characteristics, anatomical sampling or a combination of these factors.

The experimental design supports the identification of disease-associated transcriptional patterns, but causal interpretation requires additional assumptions and evidence.

### Differences between FSHD and control biopsies other than disease status

| Variable or potential source of variation | Evidence or limitation | Can I adjust for it using the deposited data? |
|---|---|---|
| Sequencing batch | FSHD biopsies occurred in batches I-IV, whereas controls occurred only in batches III and IV. | Yes, partially. Batch was included as a categorical covariate in the primary DE models. |
| Age | Age was available for FSHD biopsies but missing for all nine controls. Differences in age distribution cannot be evaluated adequately. | No. Complete-case adjustment would remove all controls. |
| Sex | Sex was available for FSHD biopsies but missing for all nine controls. | No. The required control metadata were unavailable. |
| Anatomical muscle of origin | Anatomical sampling can influence muscle gene expression. Comparable anatomical metadata for both conditions were not established in my processed dataset. | No reliable adjustment was possible with the metadata used. |
| Biopsy selection | MRI-informed selection of FSHD biopsies may influence the representation of pathological tissue characteristics. | No. An equivalent selection mechanism for both conditions was not established. |
| MRI characteristics | STIR rating, T1 rating and fat fraction were available for FSHD biopsies but unavailable for controls. | No for the primary disease-control comparison. These variables were analyzed separately within FSHD. |
| Histopathological characteristics | Pathology score, active pathology and inflammation were available for 32 FSHD biopsies but unavailable for controls. | No for the primary disease-control comparison. These variables may also represent consequences of disease. |
| Tissue cellular composition | Differences in muscle fibers, immune cells, fibroblasts and adipose tissue may contribute to bulk RNA-seq expression differences. | Not directly. Comparable quantitative cell-type proportions were unavailable in my analysis. |
| RNA-seq library size | Sequencing depth varied between biopsies. | Partially. Median-ratio size-factor normalization was applied in PyDESeq2. |
| RNA quality and upstream processing | Comparable read-level quality and RNA integrity information were not independently established. | No reliable direct adjustment was performed. |
| Sequencing instrument | The recorded instrument was Illumina HiSeq 2500 for all biopsies. | No adjustment required for the recorded variable because it had no observed variation. |
| Recorded tissue category | All biopsies were recorded as muscle biopsy. | No adjustment required for this broad category, although it does not establish identical anatomical muscle origin. |
| Participant-level dependence | Independence of all biopsy-level observations was not independently established. | No participant-level correlation model was fitted. |

Some variables in this table represent confirmed differences in the deposited metadata, whereas others represent potential sources of variation that could not be assessed adequately.

In particular, missing age and sex information for controls does not demonstrate that the two conditions differed in these characteristics. It means that balance cannot be verified and potential confounding cannot be excluded.

### Partial confounding between sequencing batch and disease status

The batch distribution was:

| Sequencing batch | Control | FSHD | Total |
|---|---:|---:|---:|
| I | 0 | 5 | 5 |
| II | 0 | 5 | 5 |
| III | 6 | 16 | 22 |
| IV | 3 | 8 | 11 |
| Total | 9 | 34 | 43 |

Ten of the 34 FSHD biopsies (29.41%) belonged to batches without control biopsies.

Both conditions were represented in batches III and IV, meaning that batch and disease status were not completely confounded.

The batch-adjusted design matrix for the overall disease comparison was full rank, with rank 5/5. The corresponding group-specific design matrix was also full rank, with rank 8/8.

Therefore, the additive batch-adjusted models were statistically estimable.

However, full rank does not guarantee that all confounding has been eliminated. The absence of controls in batches I and II limits direct within-batch comparisons and makes the analysis dependent on the assumptions of the additive statistical model.

I selected the following primary design formulas:

- Overall disease comparison: `~ batch + condition`.
- Group-specific comparisons: `~ batch + group`.

The unadjusted models were retained as sensitivity analyses.

### Consequences of batch adjustment

Batch adjustment substantially changed the number of statistically significant genes.

| Comparison | Significant without batch | Significant with batch |
|---|---:|---:|
| FSHD vs Control | 6,557 | 3,543 |
| G1 vs Control | 3,150 | 786 |
| G2 vs Control | 366 | 209 |
| G3 vs Control | 3,808 | 1,888 |
| G4 vs Control | 9,615 | 6,106 |

In the overall FSHD-versus-Control comparison, the number of significant genes decreased by approximately 45.97% after batch adjustment.

Nevertheless, 3,498 genes were significant under both models, with concordant fold-change directions.

This demonstrates that some transcriptional findings were robust to the investigated model specification, whereas others were sensitive to batch adjustment.

The reduction in significant genes should not be interpreted as direct evidence that all genes losing significance were technical artifacts or false positives.

Batch adjustment can influence estimated effects, standard errors and statistical power. Furthermore, technical and biological variation may be difficult to separate when the experimental design is imbalanced.

I therefore interpret the adjusted results as disease-associated transcriptional differences conditional on the recorded batch variable, rather than as isolated causal effects of FSHD.

### Why I did not adjust for every available variable

Including additional covariates is not automatically preferable.

Age and sex could not be included because they were missing for all controls. Imputing these characteristics without reliable supporting information would introduce unverifiable assumptions.

MRI abnormalities, inflammation, fat replacement and histopathological changes may occur as part of the disease process.

Adjusting for such variables could remove biologically meaningful disease-associated variation or introduce bias, depending on their causal relationships.

The deposited RNA-seq score and expression group assignments were derived from DUX4-responsive gene expression.

Including these variables as ordinary adjustment covariates in the overall disease comparison would change the scientific question and could introduce circular interpretation.

I therefore distinguished technical adjustment from analyses of disease-associated biological characteristics.

The primary differential expression analysis adjusted for recorded batch, while clinical associations were investigated separately within the FSHD biopsies.

### One conclusion from the paper and how far my analysis supports it

I selected the published conclusion that elevated DUX4-responsive transcriptional activity is associated with MRI abnormalities and histopathological changes in FSHD muscle.

This conclusion is particularly relevant because it can be evaluated using both the deposited clinical measurements and my independently implemented biomarker score reconstruction.

#### Evidence 1 — Reproduction of the DUX4-associated expression pattern

My reconstructed four-gene biomarker score achieved a Spearman correlation of 0.995566 with the deposited RNA-seq score across 34 paired FSHD biopsies.

This demonstrates extremely strong agreement in the relative ordering of biopsies.

However, the minimum-shifted reconstructed score had a mean absolute error of 2.120995 and a mean signed difference of +2.097456.

Therefore, I reproduced the relative transcriptional activity pattern much more closely than the absolute numerical score.

#### Evidence 2 — Association with STIR abnormalities

The publication reported a positive Spearman correlation of 0.61 between RNA-seq score and STIR rating.

Using my reconstructed score, I obtained:

- Spearman rho = 0.576534.
- Number of paired biopsies = 34.
- Nominal p-value = 0.000358667.
- BH-adjusted p-value = 0.000860800.

The association remained statistically significant after correction for the 12 primary clinical correlations.

The reconstructed mean score was 10.355947 in STIR-positive biopsies compared with 2.029109 in MRI-normal biopsies.

The corresponding Mann-Whitney U test produced a BH-adjusted p-value of approximately 0.001230.

These findings support the published observation that STIR-positive muscles tend to exhibit greater DUX4-associated transcriptional activity.

Nevertheless, STIR positivity was not a perfect indicator of biomarker expression.

Using my operational threshold, 18 of 23 STIR-positive biopsies (78.26%) were classified as biomarker-positive, compared with 20 of 23 (86.96%) using the deposited-group definition.

Thus, the association was reproduced, but the classifications were not identical.

#### Evidence 3 — Association with histopathology

The publication reported a Spearman correlation of 0.63 between RNA-seq score and pathology score.

Using my reconstructed score, I obtained:

- Spearman rho = 0.571121.
- Number of paired biopsies = 32.
- Nominal p-value = 0.000640483.
- BH-adjusted p-value = 0.000975371.

This association remained statistically significant after multiple-testing correction.

I also observed positive associations between the reconstructed score and active pathology (rho = 0.686319) and inflammation (rho = 0.664523).

These results are consistent with an association between DUX4-responsive transcriptional activity and pathological characteristics of FSHD muscle.

However, the correlations were unadjusted for potential confounders and were based on the same underlying cohort as the original publication.

#### Evidence 4 — Robustness of differential expression findings

All four restricted DUX4-responsive biomarkers were significantly upregulated in Groups 3 and 4 under both the batch-adjusted and unadjusted models.

Furthermore, all 34 retained extended biomarkers were significantly upregulated in Groups 3 and 4 under the published statistical and fold-change criteria.

This supports the robustness of the DUX4-associated transcriptional pattern to the investigated batch adjustment.

Nevertheless, 20 of the 54 extended biomarkers were excluded during preprocessing, preventing complete reproduction of the published biomarker panel.

Additionally, the deposited groups were originally defined using DUX4-responsive gene expression. Consequently, the strong expression differences between these groups are partly expected by construction and do not constitute independent validation.

### What my analysis supports and what it cannot establish

| Scientific statement | Assessment |
|---|---|
| DUX4-responsive expression varies substantially across FSHD biopsies. | Supported by the reconstructed score and differential expression results. |
| Higher DUX4-associated scores are associated with STIR abnormalities. | Supported by the positive correlation and MRI group comparison. |
| Higher DUX4-associated scores are associated with histopathological changes. | Supported by positive correlations that remain significant after multiple-testing correction. |
| The exact published biomarker score and clinical correlation coefficients are reproduced. | Not fully supported; numerical discrepancies remain. |
| STIR positivity perfectly identifies biopsies with elevated DUX4-associated expression. | Not supported; several STIR-positive biopsies did not satisfy the positivity criteria. |
| DUX4 expression directly causes the observed MRI and pathology abnormalities. | Cannot be established by this observational analysis. |
| The four expression groups represent successive chronological disease stages. | Cannot be established from cross-sectional biopsies. |
| The reconstructed score is an independently validated clinical biomarker. | Not established; reconstruction and comparison used the same underlying dataset. |
| The findings generalize to all individuals with FSHD. | Not established without independent cohorts and external validation. |

### Overall conclusion

My analysis supports the qualitative conclusion that higher DUX4-responsive transcriptional activity is associated with MRI abnormalities and histopathological changes in the studied FSHD biopsies.

The associations with STIR rating and pathology score remained statistically significant after Benjamini-Hochberg correction, and the principal retained DUX4 biomarker findings were robust to the investigated batch adjustment.

However, the observational study design, incomplete control metadata, partial batch confounding, possible differences in tissue composition, and use of expression-derived groups limit causal interpretation.

The results demonstrate disease-associated transcriptional patterns rather than isolated causal effects.

They also represent computational reproduction using the original cohort, not independent biological or clinical validation.

A stronger evaluation of causality and clinical applicability would require additional evidence, including independent cohorts, longitudinal measurements, more complete participant and technical metadata, and experimental investigation of the relevant biological mechanisms.

### Supporting computational evidence

- [Step 2 QC and exploration worksheet](step2_qc.md)
- [Step 3 differential expression worksheet](step3_de.md)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Unadjusted differential expression summary](../results/step3_de/final_summary/unadjusted_de_summary.csv)
- [Score agreement report](../results/step4_comparison/score_agreement/score_agreement_report.txt)
- [Clinical association report](../results/step4_comparison/clinical_associations/clinical_association_report.txt)
- [Clinical correlation results](../results/step4_comparison/clinical_associations/clinical_correlations.csv)
- [MRI group-comparison tests](../results/step4_comparison/clinical_associations/mri_group_comparison_tests.csv)
- [Extended biomarker comparison summary](../results/step4_comparison/extended_biomarkers/extended_biomarker_comparison_summary.csv)


## What I would ask the authors

Based on the discrepancies and methodological uncertainties identified during my reproducibility analysis, I would ask the authors the following three questions.

### Question 1 — Differential expression preprocessing and statistical design

Could you provide the original executable DESeq2 analysis scripts, including the exact low-expression filtering rule, statistical design formulas, batch adjustment strategy, contrast-fitting procedure and software package versions?

**Why I would ask this:**

The choice of preprocessing and statistical design substantially influenced my ability to reproduce the published differential expression results.

My primary filtering procedure retained only 34 of the 54 extended DUX4 biomarkers and 3,132 of the 4,338 comparable published significant gene-contrast records.

Furthermore, the batch-adjusted model reproduced 68.33% of evaluable published claims, whereas the unadjusted model reproduced 94.00%.

The mean absolute difference between published and reconstructed log2 fold changes was 0.407977 with batch adjustment and 0.049077 without batch adjustment.

These findings suggest that the unadjusted model more closely approximates aspects of the published analysis, but they do not establish the original statistical design.

Access to the original scripts would help distinguish discrepancies attributable to preprocessing, statistical design and software implementation.

### Question 2 — Exact reconstruction of the DUX4 biomarker score

Could you provide the original code and intermediate transformed expression values used to calculate the four-gene DUX4 biomarker score, including the rlog settings, control-reference calculation, positivity threshold, score transformation and hierarchical clustering parameters?

**Why I would ask this:**

My VST-based reconstruction achieved a Spearman correlation of 0.995566 with the deposited RNA-seq score, demonstrating extremely strong agreement in sample ranking.

However, the minimum-shifted reconstructed score had a mean absolute error of 2.120995 and a mean signed difference of +2.097456.

The reconstructed positivity criterion also identified 18 of 23 STIR-positive biopsies as biomarker-positive, compared with the published result of 20 of 23.

Access to the original calculation procedure and intermediate values would help determine whether these differences arise from the transformation, normalization, reference calculation or other score-processing decisions.

It would also allow independent reproduction of the four expression groups rather than reliance on the deposited group assignments.

### Question 3 — Clinical correlation procedures and multiple testing

Could you provide the exact biopsy inclusion lists, clinical variable definitions, missing-value handling procedures and multiple-testing correction strategy used for the reported MRI and histopathological correlations?

**Why I would ask this:**

Even when using the deposited RNA-seq score, I obtained clinical correlation coefficients that differed from those reported in the publication.

For example, the published Spearman correlations with STIR rating and pathology score were 0.61 and 0.63, respectively, whereas my recalculated values using the deposited score were 0.555410 and 0.584203.

Therefore, the differences cannot be explained solely by my substitution of VST for rlog.

I also identified 12 explicitly reported Spearman correlation comparisons in the main article and additional correlations in Supplementary Figure 7, but I could not establish the original multiple-testing correction strategy.

Clarification of the sample selection and statistical procedures would help determine the origin of these discrepancies and improve the reproducibility of the reported clinical associations.

### Rationale for selecting these questions

I prioritized these three questions because they address the principal unresolved sources of variation identified in my analysis: preprocessing and statistical modeling, biomarker score reconstruction, and clinical statistical procedures.

Rather than asking the authors to justify differences in results, I would request the computational information needed to investigate those differences objectively.

Providing executable scripts, intermediate results and explicit analytical settings would substantially improve the transparency, reproducibility and reusability of the published research.


## Choices I made and would defend

Throughout this reproducibility project, I made several analytical decisions where the original methodology was insufficiently specified or could not be implemented exactly within the available computational environment.

I would defend the following choices because they were based on scientific reasoning, documented computational evidence and transparent assessment of their limitations rather than retrospective optimization of agreement with the publication.

### Choice 1 — Explicit sample and gene identifier validation

I validated sample identifiers, sample alignment, count integrity and gene annotation before performing statistical analysis.

During the initial QC investigation, I identified a sample-matching problem that would have incorrectly excluded one biopsy. I corrected the matching procedure using the GEO sample titles and retained the complete dataset of 43 biopsies, including 34 FSHD biopsies and nine controls.

I also used exact versioned Ensembl identifiers to match the published biomarkers and differential expression results.

This allowed me to distinguish genuine preprocessing exclusions from annotation or identifier-matching problems.

I would defend this choice because reliable statistical analysis requires correctly aligned and identifiable input data. An unnoticed sample-matching error could affect normalization, statistical power and biological interpretation throughout the workflow.

### Choice 2 — Transparent low-expression filtering

I selected a primary filtering threshold of at least 10 raw counts in at least nine biopsies.

This retained 19,258 of the original 27,506 genes, corresponding to 70.01% of the original gene universe.

I investigated alternative count thresholds of five and 20 to assess sensitivity.

Although the selected threshold retained all four restricted DUX4 biomarkers, the extended biomarker investigation revealed an important limitation.

| Minimum count threshold | Extended biomarkers retained | Retention |
|---:|---:|---:|
| 5 | 48/54 | 88.89% |
| 10 | 34/54 | 62.96% |
| 20 | 25/54 | 46.30% |

The primary threshold also excluded 1,206 of the 4,338 comparable published significant gene-contrast records.

I would defend retaining the original filtering decision because it was established before the comprehensive published result comparison.

Changing the threshold retrospectively to maximize recovery would compromise the independence of the methodological evaluation.

However, I acknowledge that the global prevalence requirement is not necessarily optimal for detecting genes expressed predominantly in small FSHD subgroups.

In a future analysis, I would evaluate a design-aware filtering strategy defined before examining agreement with the published results.

### Choice 3 — Sensitivity analysis for PCA feature selection

I performed PCA using log2(CPM + 1) expression values and investigated alternative numbers of highly variable genes.

| Number of variable genes | Combined variance explained by PC1 and PC2 |
|---:|---:|
| 500 | 73.74% |
| 1,000 | 74.97% |
| 2,000 | 75.03% |
| 5,000 | 73.68% |

I selected 2,000 highly variable genes for the main exploratory analysis.

This provided a practical representation of the dominant expression patterns while retaining a substantial number of informative features.

I would defend this choice because the sensitivity analysis demonstrated that the broad proportion of variance explained by the first two principal components was reasonably stable across the investigated feature counts.

Nevertheless, variance explained alone does not establish that a PCA representation is biologically optimal.

I therefore interpreted the PCA together with disease condition, technical metadata, expression group assignments and sample-level QC information.

### Choice 4 — Retaining unusual biopsies in the primary analysis

The PCA and QC investigation identified two particularly unusual Group 1 biopsies: 32-0016 and 01-0037.

Despite their unusual expression profiles, the available QC evidence did not establish a clear technical failure.

I therefore retained both biopsies in the primary analysis and investigated their influence separately.

Temporarily excluding these biopsies reduced the number of significant genes in the primary Group 1 comparison from 786 to 19, corresponding to a reduction of 97.58%.

Only 18 significant genes were shared between the original and reduced-sample analyses.

I would defend retaining these biopsies because statistical unusualness is not sufficient justification for excluding biological observations.

The sensitivity analysis demonstrates that the Group 1 findings depend substantially on sample composition.

However, it does not establish whether the unusual expression profiles arise from biological heterogeneity, technical variation or a combination of both.

Removing these biopsies may also affect statistical power, normalization and dispersion estimation.

I therefore reported both analyses rather than selecting whichever result appeared more convenient.

### Choice 5 — Selecting batch-adjusted differential expression as the primary analysis

I identified partial confounding between sequencing batch and disease condition.

All nine controls occurred in batches III and IV, whereas FSHD biopsies occurred in all four batches.

Ten of the 34 FSHD biopsies belonged to batches without controls.

I evaluated both batch-adjusted and unadjusted models and selected the following primary formulas:

- Overall disease comparison: `~ batch + condition`.
- Group-specific comparisons: `~ batch + group`.

The unadjusted models were retained as sensitivity analyses.

The two models produced substantially different levels of agreement with the published differential expression results.

| Reproducibility metric | With batch | Without batch |
|---|---:|---:|
| Reproduced published claims | 2,073 | 2,928 |
| Full recovery | 47.79% | 67.50% |
| Evaluable recovery | 68.33% | 94.00% |
| Pearson correlation of log2 fold changes | 0.963530 | 0.992627 |
| Mean absolute log2 fold-change error | 0.407977 | 0.049077 |

Although the unadjusted model achieved greater numerical agreement with the publication, I retained the batch-adjusted model as the primary analysis.

I would defend this decision because statistical model selection should be informed by the experimental design and potential confounding, rather than solely by agreement with previously published findings.

Nevertheless, batch adjustment does not guarantee complete removal of technical confounding, particularly in an imbalanced observational design.

The unadjusted results remain valuable for understanding the sensitivity of the findings and investigating possible differences from the original analysis.

### Choice 6 — Using VST as a documented substitute for rlog

The publication used the DESeq2 regularized logarithmic transformation to construct the DUX4-associated biomarker score.

An equivalent rlog implementation was unavailable in my selected PyDESeq2 workflow.

I therefore used a parametric variance-stabilizing transformation, calculated control-relative expression for the four biomarkers and summed their relative expression values.

The reconstructed score achieved:

- Spearman correlation with the deposited score: 0.995566.
- Pearson correlation: 0.994291.
- Concordance correlation coefficient for the minimum-shifted score: 0.921136.
- Mean absolute error: 2.120995.
- Mean signed difference: +2.097456.

I would defend this substitution because it allowed a transparent computational reconstruction using the available software.

However, I explicitly acknowledge that VST and rlog are not numerically equivalent.

I did not recalibrate the reconstructed score or optimize its positivity threshold to improve agreement with the deposited results.

The strong rank correlation supports reproduction of the relative expression pattern, while the absolute error measurements demonstrate incomplete numerical reproducibility.

### Choice 7 — Retaining the deposited expression groups

I used the deposited RNA-seq group assignments for the four FSHD expression groups rather than claiming to have independently reproduced the original hierarchical clustering.

This ensured that the group-specific differential expression contrasts corresponded to the published group definitions.

I would defend this choice because it provides a consistent basis for comparing published and reconstructed differential expression results.

However, it also introduces an important limitation.

The groups were originally defined using DUX4-responsive expression. Consequently, the strong expression differences observed for these biomarkers across groups are partly expected by construction.

I therefore distinguish reproduction of expression patterns within the deposited groups from independent validation of the biomarkers or clustering procedure.

### Choice 8 — Explicit handling of missing data and multiple testing

I did not impute unavailable clinical measurements.

Instead, I used pairwise complete observations for the clinical correlation analyses.

I applied Benjamini-Hochberg correction across 12 primary clinical correlations, consisting of six clinical variables evaluated against two score definitions.

Ten of these 12 correlations remained statistically significant after correction.

The reconstructed score retained significant positive associations with STIR rating and pathology score.

| Clinical variable | Spearman rho | BH-adjusted p-value |
|---|---:|---:|
| STIR rating | 0.576534 | 0.000861 |
| Pathology score | 0.571121 | 0.000975 |
| T1 rating | 0.397634 | 0.026092 |
| Fat fraction | 0.240826 | 0.185520 |

I treated the two MRI group-comparison tests as a separate multiple-testing family and reported sensitivity-analysis p-values as exploratory.

I would defend this approach because it avoids introducing unsupported imputed values and makes the multiple-testing burden explicit.

Nevertheless, pairwise complete analysis can be affected by non-random missingness, and multiple-testing correction does not eliminate confounding or establish causality.

### Choice 9 — Comprehensive comparison rather than selective reporting

I extracted all comparable published significant gene-contrast records from Supplementary Tables S5, S6, S8 and S10.

This produced 4,338 records representing 3,039 unique genes.

I excluded Supplementary Table S4 from the direct genome-wide recovery calculation because its two-outlier-only contrast was not equivalent to my primary Group 1 comparison.

I applied the same statistical significance, absolute log2 fold-change and direction criteria to both reconstructed models.

I also distinguished three recovery denominators:

| Recovery definition | Primary batch-adjusted model | Unadjusted sensitivity model |
|---|---:|---:|
| All published claims | 47.79% | 67.50% |
| Retained published claims | 66.19% | 93.49% |
| Evaluable published claims | 68.33% | 94.00% |

I would defend this approach because reporting only the successfully reproduced genes or only the highest recovery percentage would conceal important limitations.

The three denominators distinguish preprocessing exclusions, unavailable statistical results and statistical disagreement.

I also preserved missing adjusted p-values as unavailable rather than classifying them as nonsignificant.

The published significant gene lists do not provide complete genome-wide significance classifications. Therefore, I did not treat unreported genes as confirmed negatives or calculate unsupported genome-wide specificity measures.

### Choice 10 — Reproducible and transparent research practices

I organized the analysis into documented scripts, structured result directories and Markdown worksheets.

I recorded the software environment and analytical decisions, retained intermediate results, generated validation reports and used version control to document the development of the workflow.

For the published supplementary results, I recorded source filenames and SHA-256 checksums to improve traceability.

I preserved the primary and sensitivity analyses separately rather than overwriting earlier results.

I would defend these practices because computational reproducibility requires more than presenting final figures and statistical results.

Another researcher should be able to identify the inputs, understand the analytical decisions, inspect the intermediate outputs and rerun the documented procedures.

I also distinguished the public computational workflow from the private assignment report and respected the repository's exclusions for local data and document directories.

These practices support the FAIR principles of findability, accessibility, interoperability and reusability, although complete FAIR compliance would require a broader assessment of metadata, licensing, persistent identifiers and long-term accessibility.

### Personal reflection on open and reproducible science

This project demonstrated that access to published data is necessary but not sufficient for exact computational reproducibility.

The deposited count matrix and supplementary tables enabled substantial reproduction of the original biological findings. However, incomplete methodological specifications and differences in analytical implementation produced important discrepancies.

One of the most informative findings was that the unadjusted differential expression model reproduced more published results than the batch-adjusted model.

Rather than interpreting this as evidence that the unadjusted model was necessarily scientifically preferable, I retained the primary model selected from the experimental design and reported the discrepancy transparently.

Similarly, I did not modify the primary filtering threshold after discovering that it excluded a substantial proportion of the published extended biomarkers.

These experiences demonstrate why reproducibility should not be reduced to obtaining identical numerical results.

A reproducible analysis should also explain why particular decisions were made, how alternative choices influence the results and which conclusions remain robust.

In future research, I would aim to define analytical decisions before evaluating the desired biological outcomes, preserve executable workflows and software environments, provide complete metadata where ethically permissible, and report sensitivity analyses alongside primary results.

I would also distinguish computational reproduction using an existing dataset from independent biological validation using new observations.

### Final assessment of my analytical choices

I would defend the overall workflow because it prioritizes:

- Validated and correctly aligned input data.
- Explicit and documented preprocessing.
- Statistical models informed by the experimental design.
- Retention of biological observations unless exclusion is justified.
- Transparent sensitivity analyses.
- Appropriate handling of missing values and multiple testing.
- Comprehensive rather than selective comparison with published findings.
- Honest reporting of numerical discrepancies and unresolved limitations.
- Reusable code, traceable results and version-controlled documentation.

These choices do not establish that every analytical decision was optimal.

Instead, they provide a transparent basis for evaluating the strengths, weaknesses and reproducibility of the resulting scientific conclusions.

The principal DUX4-associated transcriptional patterns were reproduced strongly among retained biomarkers, and the reconstructed clinical associations supported the qualitative findings of Wang et al. (2019).

Nevertheless, exact computational reproduction remained incomplete.

I consider the explicit identification and quantification of these limitations an important outcome of the reproducibility project.

### Supporting computational evidence

- [Step 2 QC and exploration worksheet](step2_qc.md)
- [Step 3 differential expression worksheet](step3_de.md)
- [Filtering sensitivity results](../results/step2_qc/filtering_sensitivity.csv)
- [Potential outlier investigation](../results/step2_qc/potential_outliers.csv)
- [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Unadjusted differential expression summary](../results/step3_de/final_summary/unadjusted_de_summary.csv)
- [Score reconstruction report](../results/step4_comparison/score_reconstruction/score_reconstruction_report.txt)
- [Score agreement metrics](../results/step4_comparison/score_agreement/score_agreement_metrics.csv)
- [Clinical association report](../results/step4_comparison/clinical_associations/clinical_association_report.txt)
- [Extended biomarker filtering sensitivity](../results/step4_comparison/extended_biomarkers/filtering_sensitivity.csv)
- [Published claim database](../paper/paper_claims.csv)
- [Published supplementary source manifest](../results/step4_comparison/paper_extraction/supplementary_source_manifest.csv)
- [Genome-wide comparison report](../results/step4_comparison/genomewide_claims/genomewide_comparison_report.txt)
- [Overall published claim recovery summary](../results/step4_comparison/genomewide_claims/overall_recovery_summary.csv)
