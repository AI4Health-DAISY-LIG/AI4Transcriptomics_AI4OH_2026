# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design


### Input matrix (which file, which filter):

I used the filtered raw RNA-seq gene count matrix generated during Step 2:

`data/processed/counts_filtered.csv`

The original dataset was obtained from the GEO accession GSE115650, using the raw gene count file `GSE115650_biopsy_genecounts.csv.gz`.

The original count matrix contained 27,506 genes and 43 biological samples. Low-expression genes were removed by requiring at least 10 raw counts in at least nine samples. Nine samples corresponded to the size of the smallest disease-condition category (Control).

The selected filtering threshold retained 19,258 genes (70.01%) and removed 8,248 genes (29.99%).

| Dataset characteristic | Value |
|---|---:|
| Original number of genes | 27,506 |
| Retained genes | 19,258 |
| Removed genes | 8,248 |
| Percentage of genes retained | 70.01% |
| Total biological samples | 43 |
| FSHD samples | 34 |
| Control samples | 9 |
| Minimum raw count threshold | 10 |
| Minimum number of samples meeting the threshold | 9 |

The filtering threshold was selected following the sensitivity analysis performed in Step 2, which compared minimum count thresholds of 5, 10 and 20. The selected threshold balanced the removal of low-expression genes with the retention of potentially biologically informative genes.

All four selected DUX4-associated biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43) were retained.

For differential expression analysis, I used non-negative integer raw counts rather than CPM, log-transformed CPM, FPKM or previously normalized expression values. PyDESeq2 performs its own normalization and dispersion estimation within the negative binomial modeling framework.

Before model fitting, I validated the count matrix, sample identifiers, metadata alignment, count integrity, condition labels, batch labels and FSHD subgroup assignments.

All 27 input validation checks passed. The filtered count matrix was transposed from 19,258 genes × 43 samples to 43 samples × 19,258 genes to satisfy the PyDESeq2 input requirements.

All 43 biological samples were retained in the primary differential expression analysis.

The same filtered gene universe was used for the batch-adjusted and unadjusted models to ensure comparability between statistical designs.

**Supporting evidence:**

- [Step 2 QC and exploration worksheet](step2_qc.md)
- [Filtering sensitivity results](../results/step2_qc/filtering_sensitivity.csv)
- [Biomarker retention results](../results/step2_qc/biomarker_retention.csv)
- [Input validation script](../scripts/step3_validate_inputs.py)
- [Input validation report](../results/step3_de/input_validation/input_validation_report.txt)
- [Input validation checks](../results/step3_de/input_validation/input_validation_checks.csv)
- [Biomarker validation results](../results/step3_de/input_validation/biomarker_validation.csv)



### Design formula:

Differential expression analysis was performed using PyDESeq2 version 0.5.4, which models raw RNA-seq gene counts using negative binomial generalized linear models.

I evaluated four statistical design formulas to investigate the influence of batch adjustment on differential expression results.

| Analysis | Design formula | Purpose |
|---|---|---|
| Overall FSHD comparison | `~ condition` | Unadjusted sensitivity model |
| Overall FSHD comparison | `~ batch + condition` | Primary batch-adjusted model |
| FSHD subgroup comparisons | `~ group` | Unadjusted sensitivity model |
| FSHD subgroup comparisons | `~ batch + group` | Primary batch-adjusted model |

The condition variable contained two categories: FSHD and Control.

The group variable contained five categories: Control, G1, G2, G3 and G4. The four FSHD subgroups were defined using the RNA-seq rank provided in the original sample metadata. Control samples were assigned to a separate reference category.

Control was used as the reference category for all differential expression contrasts.

The overall condition model was used to compare all 34 FSHD samples against the nine controls. The subgroup model was fitted jointly using all 43 samples and was subsequently used to estimate four separate contrasts:

- Group 1 versus Control
- Group 2 versus Control
- Group 3 versus Control
- Group 4 versus Control

Before fitting the models, I evaluated the dimensions and numerical rank of each design matrix to assess statistical identifiability.

| Design formula | Matrix dimensions | Matrix rank | Full rank |
|---|---:|---:|---|
| `~ condition` | 43 × 2 | 2/2 | Yes |
| `~ batch + condition` | 43 × 5 | 5/5 | Yes |
| `~ group` | 43 × 5 | 5/5 | Yes |
| `~ batch + group` | 43 × 8 | 8/8 | Yes |

All four design matrices were full rank, indicating that the specified model coefficients were statistically identifiable under the additive model assumptions.

However, full rank does not guarantee precise coefficient estimates, adequate statistical power or the absence of residual confounding.

#### Selection of the primary statistical models

I selected `~ batch + condition` and `~ batch + group` as the primary statistical designs because the exploratory PCA and batch distribution assessment indicated that batch was potentially associated with gene expression variation and disease-group membership.

Although batch and disease condition were partially confounded, sufficient overlap existed to estimate the additive batch-adjusted models. All five group categories were represented in Batch III.

The inclusion of batch was therefore intended to account for potential systematic technical variation while estimating condition-associated or subgroup-associated differences in gene expression.

The unadjusted models were retained as sensitivity analyses to evaluate the dependence of the results on the statistical design.

The primary models were selected on methodological grounds rather than according to the number of significant genes or the degree of agreement with the published study.

#### Statistical significance criteria

For all comparisons, statistical significance was defined using a Benjamini–Hochberg adjusted p-value below 0.05.

No additional minimum absolute log2 fold-change threshold was imposed.

Significant genes were classified as:

- Upregulated: adjusted p-value < 0.05 and log2 fold change > 0.
- Downregulated: adjusted p-value < 0.05 and log2 fold change < 0.

Cook's distance filtering and independent filtering were enabled. Log2 fold-change shrinkage was not applied.

Genes with unavailable adjusted p-values were reported separately and were not classified as statistically significant or nonsignificant.

All primary and unadjusted sensitivity models used the same 43 biological samples and the same 19,258 filtered genes.

**Supporting evidence:**

- [Differential expression analysis script](../scripts/step3_differential_expression.py)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Batch-adjusted condition design matrix](../results/step3_de/with_batch/fitted_design_condition.csv)
- [Batch-adjusted subgroup design matrix](../results/step3_de/with_batch/fitted_design_group.csv)
- [Unadjusted condition design matrix](../results/step3_de/without_batch/fitted_design_condition.csv)
- [Unadjusted subgroup design matrix](../results/step3_de/without_batch/fitted_design_group.csv)
- [Model comparison script](../scripts/step3_compare_models.py)
- [Model comparison report](../results/step3_de/model_comparison/model_comparison_report.txt)
- [Model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv)


### Covariates included and why, or why not:

Batch was included as a categorical covariate in the primary differential expression models (`~ batch + condition` and `~ batch + group`).

The exploratory PCA performed during Step 2 indicated that batch was potentially associated with transcriptomic variation. I therefore investigated the distribution of disease conditions and FSHD subgroups across the four recorded batches before fitting the differential expression models.

#### Distribution of disease conditions across batches

| Batch | Control | FSHD | Total |
|---|---:|---:|---:|
| I | 0 | 5 | 5 |
| II | 0 | 5 | 5 |
| III | 6 | 16 | 22 |
| IV | 3 | 8 | 11 |
| **Total** | **9** | **34** | **43** |

Only two of the four batches contained both disease conditions. Ten of the 34 FSHD samples (29.41%) belonged to batches containing no control samples.

This distribution indicates partial confounding between batch and disease condition. However, the presence of both conditions in Batches III and IV allowed the additive batch-adjusted condition model to remain statistically identifiable.

#### Distribution of FSHD subgroups across batches

| Batch | Control | G1 | G2 | G3 | G4 |
|---|---:|---:|---:|---:|---:|
| I | 0 | 0 | 0 | 1 | 4 |
| II | 0 | 2 | 1 | 2 | 0 |
| III | 6 | 4 | 4 | 6 | 2 |
| IV | 3 | 4 | 0 | 4 | 0 |
| **Total** | **9** | **10** | **5** | **13** | **6** |

All five group categories were represented in Batch III.

Groups 1 and 3 shared two batches with controls, whereas Groups 2 and 4 shared only Batch III with controls.

Group 4 showed particularly incomplete batch overlap, with four of its six samples belonging to Batch I, which contained no controls.

These distributions justified the investigation of batch-adjusted models while highlighting limitations associated with incomplete overlap and unequal subgroup sizes.

#### Descriptive assessment of batch association

I calculated Cramer's V to describe the association between batch and disease-condition or subgroup membership.

| Variables | Chi-square statistic | Cramer's V | Expected cells below 5 |
|---|---:|---:|---:|
| Batch and condition | 3.4492 | 0.2832 | 6/8 (75%) |
| Batch and group | 27.2915 | 0.4600 | 18/20 (90%) |

These values provide descriptive evidence of an association between batch and the biological grouping variables.

However, the contingency tables contained many small expected cell frequencies. Therefore, the asymptotic chi-square p-values were not considered reliable evidence for statistical model selection.

The inclusion of batch was based on the experimental design, exploratory PCA, sample distribution and potential technical confounding rather than a significance test of batch association.

#### Other recorded technical variables

The instrument model and tissue variables were not included because each contained only one recorded category across all 43 samples:

- Instrument model: Illumina HiSeq 2500.
- Tissue: muscle biopsy.

Variables without recorded variation cannot explain between-sample differences as separate categorical effects in the statistical design.

Nevertheless, the common tissue label does not exclude differences in anatomical biopsy location, cellular composition or tissue pathology.

### Covariates you wanted and could not include, and why:

Age and sex were considered potential biological confounders because both can influence skeletal muscle gene expression.

However, age and sex information was unavailable for all nine control samples, while these variables were available for the 34 FSHD samples.

Including either variable in a complete-case analysis would therefore remove all control samples, making the intended FSHD-versus-Control comparisons impossible.

I decided not to impute these missing covariates because their missingness was systematically associated with disease-condition membership and there was insufficient information to support reliable imputation.

#### Covariate availability and analytical decisions

| Variable | Missing controls | Missing FSHD samples | Decision |
|---|---:|---:|---|
| Batch | 0/9 | 0/34 | Included |
| Instrument model | 0/9 | 0/34 | Excluded: no recorded variation |
| Tissue | 0/9 | 0/34 | Excluded: no recorded variation |
| Age | 9/9 | 0/34 | Excluded: unavailable for controls |
| Sex (`gender`) | 9/9 | 0/34 | Excluded: unavailable for controls |
| STIR | 9/9 | 0/34 | Excluded: missing controls and disease-related |
| T1 | 9/9 | 0/34 | Excluded: missing controls and disease-related |
| Fat fraction | 9/9 | 0/34 | Excluded: missing controls and disease-related |
| Active pathology | 9/9 | 2/34 | Excluded: missing data and disease-related |
| Inflammation | 9/9 | 2/34 | Excluded: missing data and disease-related |
| Pathology score | 9/9 | 2/34 | Excluded: missing data and disease-related |
| RNA-seq score | 9/9 | 0/34 | Excluded as an adjustment covariate |
| RNA-seq rank | 9/9 | 0/34 | Used to define FSHD subgroups only |

MRI and pathology variables were not included as adjustment covariates because they were unavailable for controls and may represent manifestations or consequences of disease-related biological processes.

Adjusting for such variables could remove biologically relevant variation and change the interpretation of the disease-associated contrast.

The RNA-seq score and RNA-seq rank were also not included as additional adjustment covariates because they were derived from gene expression information.

Including expression-derived variables in a differential expression model could introduce circularity or remove the transcriptional signal that the analysis aims to investigate.

The RNA-seq rank was used only to define the four FSHD subgroup categories, with controls assigned to a separate reference category.

#### Limitations and residual confounding

The final statistical models accounted for recorded batch effects but could not adjust for age, sex, anatomical biopsy location or differences in tissue cellular composition.

Consequently, residual biological and technical confounding cannot be excluded.

The subgroup comparisons also require particular caution because the original subgroup classification was derived from RNA-seq information. Differences in DUX4-associated gene expression between these groups are therefore not independent validation of the grouping procedure.

The primary models should be interpreted as estimating batch-adjusted associations with disease condition or subgroup membership rather than establishing causal effects of FSHD.

**Supporting evidence:**

- [Batch and covariate assessment script](../scripts/step3_assess_batch_confounding.py)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Condition distribution by batch](../results/step3_de/batch_assessment/condition_by_batch.csv)
- [Subgroup distribution by batch](../results/step3_de/batch_assessment/group_by_batch.csv)
- [Batch-condition overlap](../results/step3_de/batch_assessment/batch_condition_overlap.csv)
- [Group representation across batches](../results/step3_de/batch_assessment/group_batch_representation.csv)
- [Covariate missingness table](../results/step3_de/batch_assessment/covariate_missingness.csv)
- [Descriptive batch association statistics](../results/step3_de/batch_assessment/batch_association.csv)

![Distribution of disease conditions across batches](../results/step3_de/batch_assessment/condition_by_batch.png)

*Figure: Distribution of FSHD and control samples across the four recorded batches, illustrating incomplete batch-condition overlap.*

![Distribution of FSHD subgroups across batches](../results/step3_de/batch_assessment/group_by_batch.png)

*Figure: Distribution of controls and FSHD subgroups across batches. All five categories are represented in Batch III.*

![Covariate missingness](../results/step3_de/batch_assessment/covariate_missingness.png)

*Figure: Missing metadata values by disease condition, illustrating the systematic absence of several biological and clinical covariates in controls.*

 

### Number of samples per group:

The primary differential expression analysis included all 43 biological samples retained following the quality control and exploratory analyses performed in Step 2.

#### Overall disease-condition distribution

| Condition | Number of samples | Percentage of total samples |
|---|---:|---:|
| Control | 9 | 20.93% |
| FSHD | 34 | 79.07% |
| **Total** | **43** | **100.00%** |

#### FSHD subgroup distribution

The 34 FSHD samples were classified into four subgroups using the RNA-seq rank provided in the original sample metadata. Control samples were assigned to a separate reference category.

| Group | Number of samples | Percentage of total samples | Percentage of FSHD samples |
|---|---:|---:|---:|
| Control | 9 | 20.93% | Not applicable |
| Group 1 | 10 | 23.26% | 29.41% |
| Group 2 | 5 | 11.63% | 14.71% |
| Group 3 | 13 | 30.23% | 38.24% |
| Group 4 | 6 | 13.95% | 17.65% |
| **Total** | **43** | **100.00%** | — |

Percentages may not sum to exactly 100% because of rounding.

#### Differential expression contrasts

| Comparison | FSHD samples in the contrasted category | Reference control samples | Total samples in fitted model |
|---|---:|---:|---:|
| FSHD vs Control | 34 | 9 | 43 |
| Group 1 vs Control | 10 | 9 | 43 |
| Group 2 vs Control | 5 | 9 | 43 |
| Group 3 vs Control | 13 | 9 | 43 |
| Group 4 vs Control | 6 | 9 | 43 |

The overall disease-condition model was fitted using all 43 samples.

The subgroup model was also fitted jointly using all 43 samples, rather than fitting four independent models restricted to each FSHD subgroup and the controls. Four separate contrasts were subsequently extracted from the fitted subgroup model.

This approach allowed normalization and dispersion estimation to use information from the complete dataset while estimating subgroup-specific differences relative to controls.

#### Implications of unequal sample sizes

The experimental design was unbalanced, with 34 FSHD samples and nine controls. The FSHD subgroups also differed in size, ranging from five samples in Group 2 to 13 samples in Group 3.

PyDESeq2 can accommodate unequal group sizes. However, smaller groups may have less statistical power and greater uncertainty in estimated gene expression differences.

Consequently, differences in the numbers of statistically significant genes between subgroups cannot be interpreted exclusively as differences in biological activity or disease severity.

Other factors, including effect sizes, within-group variability, gene expression abundance, batch distribution and dispersion estimates, may also influence the differential expression results.

The same nine control samples were used as the reference category for all subgroup comparisons. Therefore, the resulting contrasts are not statistically independent.

#### Sample retention and outlier sensitivity

Two potential PCA outliers (32-0016 and 01-0037) were identified during Step 2. Both samples belonged to Group 1.

I retained both samples in the primary analysis because there was insufficient evidence of technical failure to justify permanent exclusion.

An additional exploratory sensitivity analysis was performed by temporarily excluding these two samples and refitting the batch-adjusted subgroup model.

| Group | Primary analysis | Reduced sensitivity analysis |
|---|---:|---:|
| Control | 9 | 9 |
| Group 1 | 10 | 8 |
| Group 2 | 5 | 5 |
| Group 3 | 13 | 13 |
| Group 4 | 6 | 6 |
| **Total** | **43** | **41** |

The reduced model retained all four batches, all five group categories and the original filtered gene universe of 19,258 genes.

The reduced design matrix had dimensions of 41 × 8 and remained full rank (8/8).

The reduced model was used exclusively to investigate the sensitivity of the Group 1 differential expression results to sample exclusion. It did not replace the primary analysis.

**Supporting evidence:**

- [Input validation report](../results/step3_de/input_validation/input_validation_report.txt)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Subgroup distribution across batches](../results/step3_de/batch_assessment/group_by_batch.csv)
- [Potential PCA outliers identified during Step 2](../results/step2_qc/potential_outliers.csv)
- [Temporarily excluded samples](../results/step3_de/outlier_sensitivity/excluded_samples.csv)
- [Reduced sample distribution](../results/step3_de/outlier_sensitivity/reduced_batch_group_distribution.csv)
- [Outlier sensitivity report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt)

 

## Results


### Differential expression results

The following table summarizes the primary differential expression results obtained using PyDESeq2 version 0.5.4.

The batch-adjusted design formulas were `~ batch + condition` for the overall FSHD comparison and `~ batch + group` for the four subgroup comparisons.

Statistical significance was defined as a Benjamini–Hochberg adjusted p-value below 0.05, without an additional minimum absolute log2 fold-change threshold.

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,220 | 3,543 | 2,829 | 714 |
| Group 1 vs Control | 19,180 | 786 | 736 | 50 |
| Group 2 vs Control | 19,180 | 209 | 194 | 15 |
| Group 3 vs Control | 19,180 | 1,888 | 1,509 | 379 |
| Group 4 vs Control | 19,180 | 6,106 | 3,657 | 2,449 |

#### Definition of genes tested

All models were fitted using the same filtered gene universe of 19,258 genes.

For the purposes of the results table, genes tested were defined as genes with available adjusted p-values, meaning that they could be evaluated against the selected statistical significance threshold.

| Comparison | Input genes | Available raw p-values | Available adjusted p-values | Unavailable adjusted p-values |
|---|---:|---:|---:|---:|
| FSHD vs Control | 19,258 | 19,220 | 19,220 | 38 |
| Group 1 vs Control | 19,258 | 19,180 | 19,180 | 78 |
| Group 2 vs Control | 19,258 | 19,180 | 19,180 | 78 |
| Group 3 vs Control | 19,258 | 19,180 | 19,180 | 78 |
| Group 4 vs Control | 19,258 | 19,180 | 19,180 | 78 |

Genes with unavailable adjusted p-values were not treated as statistically nonsignificant. They were reported separately because their significance status could not be evaluated.

The numbers of available raw and adjusted p-values were identical within each of the five primary comparisons.

#### Proportion and direction of differential expression

| Comparison | Significant genes (% of tested genes) | Upregulated (% of significant genes) | Downregulated (% of significant genes) |
|---|---:|---:|---:|
| FSHD vs Control | 18.43% | 79.85% | 20.15% |
| Group 1 vs Control | 4.10% | 93.64% | 6.36% |
| Group 2 vs Control | 1.09% | 92.82% | 7.18% |
| Group 3 vs Control | 9.84% | 79.93% | 20.07% |
| Group 4 vs Control | 31.84% | 59.89% | 40.11% |

#### Interpretation of the primary results

The overall comparison between FSHD and control samples identified 3,543 statistically significant differentially expressed genes, representing 18.43% of genes with available adjusted p-values.

Of these genes, 2,829 were upregulated and 714 were downregulated in FSHD relative to controls, indicating a predominance of positive expression changes.

The subgroup analyses revealed substantial heterogeneity in the extent and direction of differential expression.

Group 1 contained 786 significant genes, despite showing very limited expression of the selected DUX4-associated biomarkers. Most significant genes in this group were upregulated (93.64%).

Group 2 contained the smallest number of significant genes (209). Its relatively small sample size of five FSHD biopsies may contribute to reduced statistical power, although differences in biological activity, effect sizes and within-group variability may also influence this result.

Group 3 contained 1,888 significant genes, indicating more extensive detectable transcriptomic differences relative to controls than Groups 1 and 2.

Group 4 contained the largest number of significant genes (6,106), representing 31.84% of genes with available adjusted p-values. This group also showed substantial differential expression in both directions, including 3,657 upregulated and 2,449 downregulated genes.

Although Groups 3 and 4 exhibited more extensive differential expression than Groups 1 and 2, the number of significant genes did not increase monotonically across all four RNA-seq ranks because Group 2 contained fewer significant genes than Group 1.

These findings are consistent with substantial transcriptomic heterogeneity among FSHD biopsies.

However, significant gene counts alone cannot establish disease severity, causal mechanisms or temporal disease progression. They are influenced by sample size, expression abundance, effect sizes, biological variability, batch distribution and statistical power.

The subgroup categories were derived from RNA-seq information, which also limits the independence of expression-based comparisons between these groups.

The batch-adjusted results were retained as the primary findings. Unadjusted results and the reduced-sample Group 1 analysis were retained separately as sensitivity analyses.

#### Results validation

The final summary script verified consistency between the individual differential expression result files and the reported summary statistics.

All ten model-comparison summary validation checks passed, covering five contrasts under each of the two statistical designs.

For every primary comparison, the number of significant genes was equal to the sum of upregulated and downregulated significant genes.

No additional statistical models were fitted during the final summary stage.

**Supporting evidence:**

- [Final differential expression summary script](../scripts/step3_final_summary.py)
- [Final differential expression summary report](../results/step3_de/final_summary/final_de_summary_report.txt)
- [Worksheet results table](../results/step3_de/final_summary/worksheet_de_table.csv)
- [Primary batch-adjusted results summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Unadjusted results summary](../results/step3_de/final_summary/unadjusted_de_summary.csv)
- [Combined results summary](../results/step3_de/final_summary/combined_de_summary.csv)

**Complete primary differential expression result files:**

- [FSHD vs Control](../results/step3_de/with_batch/de_FSHD_vs_Control.csv)
- [Group 1 vs Control](../results/step3_de/with_batch/de_G1_vs_Control.csv)
- [Group 2 vs Control](../results/step3_de/with_batch/de_G2_vs_Control.csv)
- [Group 3 vs Control](../results/step3_de/with_batch/de_G3_vs_Control.csv)
- [Group 4 vs Control](../results/step3_de/with_batch/de_G4_vs_Control.csv)




### Figures: MA plots, volcano plots and p-value histograms

Diagnostic figures were generated for all five differential expression contrasts under both the batch-adjusted and unadjusted statistical designs.

The following figures correspond to the primary batch-adjusted models (`~ batch + condition` and `~ batch + group`).

All figures were generated programmatically from the PyDESeq2 differential expression results.

#### Interpretation of the diagnostic figures

The MA plots display log2 fold change against log10(baseMean + 1), where baseMean represents the average normalized gene count across samples in the fitted model.

The volcano plots display log2 fold change on the horizontal axis and negative log10 of the raw p-value on the vertical axis.

In both the MA and volcano plots, red points identify genes with adjusted p-values below 0.05. Grey points represent genes not classified as statistically significant, including genes with unavailable adjusted p-values where they can be plotted.

Positive log2 fold changes indicate higher estimated expression in FSHD or the relevant FSHD subgroup relative to controls. Negative log2 fold changes indicate lower estimated expression relative to controls.

The p-value histograms display the distribution of available raw p-values using 50 bins.

No additional minimum absolute log2 fold-change threshold was applied, and the reported log2 fold changes were not subjected to shrinkage.

#### 1. FSHD versus Control

![MA plot for FSHD versus Control](../results/step3_de/with_batch/ma_FSHD_vs_Control.png)

*Figure 1. MA plot for the batch-adjusted FSHD-versus-Control comparison.*

The MA plot shows differential expression across a broad range of average gene expression levels. Significant positive fold changes predominate, consistent with the identification of 2,829 upregulated and 714 downregulated genes.

Greater fold-change variability among lower-abundance genes warrants caution when interpreting extreme estimates.

![Volcano plot for FSHD versus Control](../results/step3_de/with_batch/volcano_FSHD_vs_Control.png)

*Figure 2. Volcano plot for the batch-adjusted FSHD-versus-Control comparison.*

The volcano plot demonstrates substantial differential expression, with a predominance of statistically significant positive expression changes.

Prominent genes include COMP, CDKN1A, PLA2G2A, PRG4 and TNC. These genes are associated with biological processes including extracellular matrix organization, tissue remodeling, cellular stress and inflammatory responses.

These functional associations provide hypotheses for biological interpretation but do not constitute a formal pathway enrichment analysis.

![P-value histogram for FSHD versus Control](../results/step3_de/with_batch/pvalue_histogram_FSHD_vs_Control.png)

*Figure 3. Distribution of raw p-values for the batch-adjusted FSHD-versus-Control comparison.*

The histogram exhibits a pronounced accumulation of small p-values followed by a comparatively flatter distribution at larger p-values. This pattern is compatible with the presence of differential expression signals among the tested genes.

#### 2. Group 1 versus Control

![MA plot for Group 1 versus Control](../results/step3_de/with_batch/ma_G1_vs_Control.png)

*Figure 4. MA plot for the batch-adjusted Group 1-versus-Control comparison.*

The MA plot shows a marked predominance of significant positive fold changes. Of the 786 significant genes, 736 were upregulated and 50 were downregulated.

This indicates detectable transcriptomic differences in Group 1 despite the absence of statistically significant differential expression of the four selected DUX4-associated biomarkers.

![Volcano plot for Group 1 versus Control](../results/step3_de/with_batch/volcano_G1_vs_Control.png)

*Figure 5. Volcano plot for the batch-adjusted Group 1-versus-Control comparison.*

The volcano plot highlights several genes with positive expression changes, including COMP, PRG4, TNMD, TNC and CTGF.

These genes suggest potential involvement of extracellular matrix organization and tissue remodeling. However, the observed associations may also reflect biopsy heterogeneity, cellular composition or residual confounding.

![P-value histogram for Group 1 versus Control](../results/step3_de/with_batch/pvalue_histogram_G1_vs_Control.png)

*Figure 6. Distribution of raw p-values for the batch-adjusted Group 1-versus-Control comparison.*

The histogram shows an excess of small p-values followed by a relatively flat distribution at larger p-values.

This pattern is compatible with detectable differential expression in Group 1, although the sensitivity of these findings to individual samples requires further consideration.

#### 3. Group 2 versus Control

![MA plot for Group 2 versus Control](../results/step3_de/with_batch/ma_G2_vs_Control.png)

*Figure 7. MA plot for the batch-adjusted Group 2-versus-Control comparison.*

The MA plot contains comparatively few statistically significant genes, with 194 upregulated and 15 downregulated genes.

The smaller number of significant genes may partly reflect the limited sample size of Group 2, which contains five FSHD biopsies.

![Volcano plot for Group 2 versus Control](../results/step3_de/with_batch/volcano_G2_vs_Control.png)

*Figure 8. Volcano plot for the batch-adjusted Group 2-versus-Control comparison.*

The volcano plot shows fewer significant expression changes than the other primary comparisons.

Prominent genes include IGSF1 and members of the early growth response gene family, including EGR1, EGR2 and EGR3.

These findings provide potential biological hypotheses, but the relatively small sample size and incomplete batch overlap limit interpretation.

![P-value histogram for Group 2 versus Control](../results/step3_de/with_batch/pvalue_histogram_G2_vs_Control.png)

*Figure 9. Distribution of raw p-values for the batch-adjusted Group 2-versus-Control comparison.*

An accumulation of small p-values is present but is less pronounced than in the other subgroup comparisons.

This is consistent with the smaller number of significant genes identified in Group 2.

#### 4. Group 3 versus Control

![MA plot for Group 3 versus Control](../results/step3_de/with_batch/ma_G3_vs_Control.png)

*Figure 10. MA plot for the batch-adjusted Group 3-versus-Control comparison.*

The MA plot shows more extensive differential expression than Groups 1 and 2, with significant changes in both directions.

Among the 1,888 significant genes, 1,509 were upregulated and 379 were downregulated.

![Volcano plot for Group 3 versus Control](../results/step3_de/with_batch/volcano_G3_vs_Control.png)

*Figure 11. Volcano plot for the batch-adjusted Group 3-versus-Control comparison.*

The volcano plot highlights prominent positive expression changes involving genes such as CCNA1, KHDC1L, MYL4 and ZSCAN4.

All four selected DUX4-associated biomarkers were significantly upregulated in this comparison.

However, because the FSHD subgroups were defined using RNA-seq information, these biomarker findings cannot be regarded as independent validation of the subgroup classification.

![P-value histogram for Group 3 versus Control](../results/step3_de/with_batch/pvalue_histogram_G3_vs_Control.png)

*Figure 12. Distribution of raw p-values for the batch-adjusted Group 3-versus-Control comparison.*

The histogram shows a pronounced accumulation of small p-values, followed by a comparatively flatter distribution.

This pattern is consistent with the more extensive differential expression observed in Group 3 relative to Groups 1 and 2.

#### 5. Group 4 versus Control

![MA plot for Group 4 versus Control](../results/step3_de/with_batch/ma_G4_vs_Control.png)

*Figure 13. MA plot for the batch-adjusted Group 4-versus-Control comparison.*

The MA plot demonstrates extensive differential expression across a broad range of average normalized gene abundances.

Group 4 contained the largest number of significant genes, with 3,657 upregulated and 2,449 downregulated genes.

The substantial number of significant negative fold changes distinguishes this group from Groups 1 and 2, in which positive fold changes strongly predominated.

Extreme fold-change estimates should nevertheless be interpreted in relation to expression abundance and statistical uncertainty, particularly because fold-change shrinkage was not applied.

![Volcano plot for Group 4 versus Control](../results/step3_de/with_batch/volcano_G4_vs_Control.png)

*Figure 14. Volcano plot for the batch-adjusted Group 4-versus-Control comparison.*

The volcano plot shows extensive statistically significant expression changes in both directions.

Prominent genes include CCNA1, KHDC1L, ZSCAN4 and several members of the PRAMEF gene family.

All four selected DUX4-associated biomarkers were significantly upregulated, with larger estimated log2 fold changes than in Group 3.

These findings are consistent with substantial transcriptomic differences in Group 4, although they do not establish temporal disease progression or causal mechanisms.

![P-value histogram for Group 4 versus Control](../results/step3_de/with_batch/pvalue_histogram_G4_vs_Control.png)

*Figure 15. Distribution of raw p-values for the batch-adjusted Group 4-versus-Control comparison.*

The histogram shows the strongest accumulation of small p-values among the five primary comparisons, consistent with the identification of 6,106 significant genes.

#### Overall interpretation and limitations

The MA plots, volcano plots and p-value histograms provide complementary descriptions of the differential expression results.

The plots demonstrate substantial heterogeneity among the FSHD subgroups, with Group 4 exhibiting the most extensive detectable differential expression and Group 2 exhibiting the least.

The predominance of positive fold changes in Groups 1 and 2 contrasts with the more extensive bidirectional expression changes observed in Group 4.

Nevertheless, these figures were generated from the same fitted statistical models and do not provide independent validation of the differential expression findings.

An accumulation of small raw p-values is compatible with genuine differential expression but may also be influenced by residual confounding or model misspecification.

The diagnostic plots alone cannot establish that all model assumptions are satisfied or that the nominal false discovery rate is achieved.

Differences in sample size, biological variability, expression abundance and batch representation must also be considered.

The unadjusted diagnostic figures were retained separately for sensitivity analysis.

**Supporting evidence:**

- [Differential expression analysis script](../scripts/step3_differential_expression.py)
- [Primary batch-adjusted results and figures](../results/step3_de/with_batch/)
- [Unadjusted sensitivity results and figures](../results/step3_de/without_batch/)
- [Primary model summary](../results/step3_de/with_batch/de_summary.csv)
- [Model comparison report](../results/step3_de/model_comparison/model_comparison_report.txt)




### Top 10 genes by adjusted p-value for one comparison of my choice, with log2 fold change

I selected the overall FSHD-versus-Control comparison from the primary batch-adjusted differential expression model (`~ batch + condition`).

This comparison was selected because it summarizes disease-associated transcriptomic differences across all 34 FSHD samples relative to the nine controls, rather than focusing exclusively on a particular RNA-seq-defined subgroup.

Genes were ranked in ascending order of Benjamini–Hochberg adjusted p-value. Raw p-values and Ensembl gene identifiers were used as secondary sorting criteria to ensure reproducible ranking when adjusted p-values were identical.

| Rank | Gene symbol | Log2 fold change | Adjusted p-value | Direction |
|---:|---|---:|---:|---|
| 1 | COMP | 7.698337 | 1.487584e-11 | Upregulated |
| 2 | CDKN1A | 3.273520 | 3.043692e-09 | Upregulated |
| 3 | PLA2G2A | 5.968945 | 9.262349e-08 | Upregulated |
| 4 | PRG4 | 4.667968 | 9.262349e-08 | Upregulated |
| 5 | TNC | 3.352875 | 1.146875e-07 | Upregulated |
| 6 | TNMD | 5.114174 | 1.484868e-07 | Upregulated |
| 7 | EPB41L3 | 1.642169 | 3.429301e-07 | Upregulated |
| 8 | MYL4 | 3.919724 | 2.458473e-06 | Upregulated |
| 9 | TNFAIP6 | 1.752063 | 2.549214e-06 | Upregulated |
| 10 | CTGF | 2.111337 | 2.549214e-06 | Upregulated |

All ten genes were significantly upregulated in FSHD relative to controls.

#### Biological interpretation

The most statistically significant gene was COMP, with a log2 fold change of 7.698337 and an adjusted p-value of 1.487584e-11.

COMP encodes cartilage oligomeric matrix protein, an extracellular matrix-associated protein. Its strong upregulation suggests potential alterations in extracellular matrix organization and tissue remodeling in FSHD biopsies.

Several other highly ranked genes are also associated with extracellular matrix biology, tissue repair, inflammatory responses or muscle-related processes.

| Gene | General biological function |
|---|---|
| COMP | Extracellular matrix organization and structural interactions |
| CDKN1A | Cell-cycle regulation and cellular stress responses |
| PLA2G2A | Phospholipid metabolism and inflammatory processes |
| PRG4 | Extracellular matrix-associated lubrication and tissue homeostasis |
| TNC | Extracellular matrix remodeling and tissue repair |
| TNMD | Connective tissue differentiation and organization |
| EPB41L3 | Membrane organization and cytoskeletal interactions |
| MYL4 | Muscle-associated contractile protein |
| TNFAIP6 | Inflammatory responses and extracellular matrix organization |
| CTGF (CCN2) | Connective tissue remodeling and fibrosis-associated signaling |

The presence of multiple extracellular matrix-associated genes, including COMP, PRG4, TNC and CTGF, suggests that tissue remodeling may contribute to the transcriptomic differences observed between FSHD and control biopsies.

The upregulation of PLA2G2A and TNFAIP6 is also compatible with inflammatory processes, while CDKN1A may reflect alterations in cellular stress responses and cell-cycle regulation.

MYL4 expression may reflect changes in muscle-associated transcriptional programs, potentially including muscle remodeling or regeneration.

These observations provide biologically plausible hypotheses concerning the processes associated with FSHD muscle pathology.

However, these functional descriptions are based on general gene annotations and do not constitute a formal pathway enrichment analysis.

#### Interpretation of fold-change magnitude

COMP exhibited the largest estimated log2 fold change among the ten most statistically significant genes.

A log2 fold change of approximately 7.70 corresponds to an estimated expression ratio of approximately 208-fold between FSHD and controls under the fitted model.

Nevertheless, large fold-change estimates should be interpreted alongside normalized expression abundance, standard errors and sample-level variability.

Log2 fold-change shrinkage was not applied in this analysis. Consequently, extreme estimates, particularly for low-abundance genes, may be less stable than their magnitude alone suggests.

#### Relationship to DUX4-associated biomarkers

None of the four selected DUX4-associated biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43) appeared among the ten most statistically significant genes in the overall comparison.

However, all four biomarkers were significantly upregulated in the overall batch-adjusted FSHD-versus-Control analysis.

Their absence from the top ten therefore does not indicate an absence of DUX4-associated transcriptional activity.

Statistical ranking depends on both estimated effect size and uncertainty. Genes with large fold changes do not necessarily have the smallest adjusted p-values.

The highly ranked genes may reflect a combination of disease-associated transcriptional changes, downstream tissue responses, differences in cellular composition and residual confounding.

These results do not establish that the identified genes are direct DUX4 transcriptional targets or causal drivers of FSHD.

#### Limitations

The top ten genes were selected from a single dataset and statistical model. Their ranking may be influenced by sample composition, expression abundance, biological variability and the selected statistical design.

Although batch was included as a covariate, adjustment for age and sex was not possible because these metadata were unavailable for controls.

Independent biological validation and formal functional enrichment analyses would be required to establish the broader biological significance of these findings.

**Supporting evidence:**

- [Biomarker and top 10 gene analysis script](../scripts/step3_biomarker_analysis.py)
- [Top 10 genes for FSHD versus Control](../results/step3_de/biomarker_analysis/top10_FSHD_vs_Control.csv)
- [Top 10 genes for all primary comparisons](../results/step3_de/biomarker_analysis/top10_primary_all_comparisons.csv)
- [Top 10 genes across both statistical designs](../results/step3_de/biomarker_analysis/top10_all_models.csv)
- [Biomarker analysis report](../results/step3_de/biomarker_analysis/biomarker_analysis_report.txt)
- [Complete primary FSHD-versus-Control results](../results/step3_de/with_batch/de_FSHD_vs_Control.csv)
- [FSHD-versus-Control volcano plot](../results/step3_de/with_batch/volcano_FSHD_vs_Control.png)



## Checks


### 1. Assessment of the p-value histogram

**Question:** Describe the p-value histogram: a flat part with a spike near 0, or another shape?

#### Expected statistical distribution

Under the null hypothesis, raw p-values from a well-calibrated continuous statistical test are expected to follow an approximately uniform distribution.

When a dataset contains genuinely differentially expressed genes, an accumulation of small p-values may occur, producing a spike near zero alongside a comparatively flat distribution at larger p-values.

I examined the raw p-value histograms generated for all five primary batch-adjusted differential expression comparisons.

Each histogram was constructed using 50 bins across the p-value range from 0 to 1.

#### Observed histogram distributions

All five primary comparisons exhibited an accumulation of small raw p-values near zero, followed by a decreasing frequency and a comparatively flatter distribution at larger p-values.

However, the magnitude of the accumulation differed substantially between comparisons.

| Comparison | Observed histogram shape | Approximate first-bin frequency | Significant genes (padj < 0.05) |
|---|---|---:|---:|
| FSHD vs Control | Pronounced spike near zero with a relatively flat tail | 4,600 | 3,543 |
| Group 1 vs Control | Clear accumulation near zero with a comparatively flat tail | 2,700 | 786 |
| Group 2 vs Control | Smaller accumulation near zero with a relatively flat tail | 1,300 | 209 |
| Group 3 vs Control | Pronounced accumulation near zero with a comparatively flat tail | 3,530 | 1,888 |
| Group 4 vs Control | Very strong accumulation near zero with a comparatively flat tail | 6,500 | 6,106 |

The first-bin frequencies are approximate visual estimates from the generated histograms, rather than exact computational bin counts. The numbers of statistically significant genes were obtained directly from the differential expression results.

#### Overall FSHD versus Control comparison

The overall FSHD-versus-Control histogram showed a pronounced spike near zero, followed by a decreasing frequency and a relatively flat distribution at larger p-values.

This pattern is compatible with the presence of substantial differential expression between FSHD and control biopsies.

Following Benjamini–Hochberg multiple-testing correction, 3,543 genes were classified as statistically significant, including 2,829 upregulated and 714 downregulated genes.

#### Comparison between FSHD subgroups

Among the four FSHD subgroups, the accumulation of small raw p-values was strongest in Group 4, followed by Group 3, Group 1 and Group 2.

This ordering was consistent with the number of statistically significant genes identified after multiple-testing correction:

- Group 4: 6,106 significant genes.
- Group 3: 1,888 significant genes.
- Group 1: 786 significant genes.
- Group 2: 209 significant genes.

The particularly strong accumulation near zero in Group 4 is consistent with extensive detectable transcriptomic differences relative to controls.

Group 2 showed the weakest accumulation of small p-values. This may reflect its relatively small sample size, differences in biological activity, effect sizes or within-group variability.

Group 1 nevertheless exhibited a clear accumulation of small p-values despite the absence of statistically significant differential expression of the four selected DUX4-associated biomarkers.

This suggests that detectable transcriptomic differences in Group 1 are not restricted to the selected DUX4-associated genes.

#### Assessment of potentially unusual patterns

Visual inspection did not reveal a pronounced accumulation of p-values near one or a dominant isolated secondary peak in the primary histograms.

The main observed pattern was therefore an excess of small p-values combined with a comparatively flatter distribution at larger p-values.

Nevertheless, the distribution was not perfectly uniform outside the initial peak, and visual inspection alone cannot establish that the statistical model is correctly specified.

#### Raw p-values versus adjusted p-values

The histograms display raw p-values, whereas the differential expression results were classified using Benjamini–Hochberg adjusted p-values below 0.05.

Because thousands of genes were tested simultaneously, the number of genes in the first raw p-value histogram bin cannot be interpreted as the number of statistically significant differentially expressed genes.

Multiple-testing correction was applied to control the false discovery rate under the relevant statistical assumptions.

Genes with unavailable raw p-values were not represented in the histograms, and genes with unavailable adjusted p-values were not classified as statistically nonsignificant.

#### Limitations and critical interpretation

Although the observed histogram shapes are compatible with genuine differential expression, an excess of small p-values may also arise from residual confounding, model misspecification or other systematic effects.

The histograms therefore cannot independently establish:

- That all statistical model assumptions are satisfied.
- That batch effects have been completely removed.
- That the nominal false discovery rate is achieved.
- That every significant gene represents a genuine biological effect.
- That the observed differences establish causal mechanisms or temporal disease progression.

Furthermore, the p-value histograms and significant gene counts originate from the same fitted models. Their agreement represents internal consistency rather than independent biological validation.

The influence of batch adjustment and sample composition was therefore investigated through separate sensitivity analyses.

#### Conclusion

The primary raw p-value histograms displayed the general pattern of a spike near zero followed by a comparatively flat distribution at larger p-values.

This pattern is compatible with the presence of differential expression signals in the dataset.

The strength of the accumulation differed across the FSHD subgroups, with Group 4 showing the strongest signal and Group 2 the weakest.

However, these observations were interpreted cautiously and in conjunction with the MA plots, volcano plots, sample metadata, batch-adjustment comparisons and outlier sensitivity analysis.

**Supporting evidence:**

- [FSHD-versus-Control p-value histogram](../results/step3_de/with_batch/pvalue_histogram_FSHD_vs_Control.png)
- [Group 1-versus-Control p-value histogram](../results/step3_de/with_batch/pvalue_histogram_G1_vs_Control.png)
- [Group 2-versus-Control p-value histogram](../results/step3_de/with_batch/pvalue_histogram_G2_vs_Control.png)
- [Group 3-versus-Control p-value histogram](../results/step3_de/with_batch/pvalue_histogram_G3_vs_Control.png)
- [Group 4-versus-Control p-value histogram](../results/step3_de/with_batch/pvalue_histogram_G4_vs_Control.png)
- [Differential expression analysis script](../scripts/step3_differential_expression.py)
- [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Model comparison report](../results/step3_de/model_comparison/model_comparison_report.txt)
- [Group 1 outlier sensitivity report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt)



### 2. Sensitivity of differential expression results to batch adjustment

**Question:** Run the analysis with and without batch in the design. Report how many genes are significant in both, and in one only.

#### Statistical designs compared

To evaluate the influence of potential technical confounding, I performed differential expression analysis using two alternative statistical designs.

| Analysis | Without batch adjustment | With batch adjustment |
|---|---|---|
| Overall FSHD versus Control | `~ condition` | `~ batch + condition` |
| FSHD subgroup comparisons | `~ group` | `~ batch + group` |

Both approaches used PyDESeq2 version 0.5.4, the same 43 samples, the same filtered universe of 19,258 genes and the same statistical significance threshold of Benjamini–Hochberg adjusted p-value below 0.05.

No additional minimum absolute log2 fold-change threshold was applied.

The four subgroup contrasts were obtained from a joint model containing all five groups, including the control reference group.

All four statistical design matrices were full rank.

The unadjusted and batch-adjusted results were saved in separate directories to preserve both analyses and prevent overwriting.

#### Comparison of significant gene sets

Differential expression results were matched using Ensembl gene identifiers.

All 19,258 gene identifiers were successfully matched between the two statistical designs for each comparison.

| Comparison | Significant without batch | Significant with batch | Significant in both | Significant without batch only | Significant with batch only |
|---|---:|---:|---:|---:|---:|
| FSHD vs Control | 6,557 | 3,543 | 3,498 | 3,059 | 45 |
| Group 1 vs Control | 3,150 | 786 | 776 | 2,374 | 10 |
| Group 2 vs Control | 366 | 209 | 179 | 187 | 30 |
| Group 3 vs Control | 3,808 | 1,888 | 1,859 | 1,949 | 29 |
| Group 4 vs Control | 9,615 | 6,106 | 5,912 | 3,703 | 194 |

The significant gene counts were internally consistent for all five comparisons.

For each comparison, the number of significant genes in the unadjusted model was equal to the number of shared significant genes plus the number significant only in the unadjusted model.

Similarly, the number of significant genes in the batch-adjusted model was equal to the number of shared significant genes plus the number significant only in the batch-adjusted model.

![Significant gene counts with and without batch adjustment](../results/step3_de/model_comparison/significant_gene_counts.png)

*Figure 16. Comparison of statistically significant gene counts between the unadjusted and batch-adjusted models.*

Batch adjustment reduced the total number of statistically significant genes in all five comparisons.

However, some genes were significant only after batch adjustment, demonstrating that inclusion of batch did not simply remove genes from the original significant gene sets.

![Significant gene overlap between statistical designs](../results/step3_de/model_comparison/significant_gene_overlap.png)

*Figure 17. Shared and model-specific significant genes for each differential expression comparison.*

#### Quantitative assessment of reproducibility

I quantified the agreement between significant gene sets using Jaccard similarity, significant gene retention and the net percentage reduction in significant gene counts.

Let A represent the set of significant genes obtained without batch adjustment and B represent the set obtained with batch adjustment.

The metrics were calculated as follows:

- Jaccard similarity = number of genes significant in both models divided by the number significant in either model.
- Significant gene retention (%) = 100 × number significant in both models divided by the number significant without batch adjustment.
- Net reduction (%) = 100 × (number significant without batch adjustment minus number significant with batch adjustment) divided by the number significant without batch adjustment.

| Comparison | Significant in either model | Jaccard similarity | Retention (%) | Net reduction (%) |
|---|---:|---:|---:|---:|
| FSHD vs Control | 6,602 | 0.5298 | 53.35 | 45.97 |
| Group 1 vs Control | 3,160 | 0.2456 | 24.63 | 75.05 |
| Group 2 vs Control | 396 | 0.4520 | 48.91 | 42.90 |
| Group 3 vs Control | 3,837 | 0.4845 | 48.82 | 50.42 |
| Group 4 vs Control | 9,809 | 0.6027 | 61.49 | 36.50 |

![Jaccard similarity between significant gene sets](../results/step3_de/model_comparison/jaccard_similarity.png)

*Figure 18. Jaccard similarity between significant gene sets obtained with and without batch adjustment.*

Group 4 exhibited the greatest agreement between significant gene sets, with a Jaccard similarity of 0.6027 and retention of 61.49%.

Group 1 exhibited the lowest agreement, with a Jaccard similarity of 0.2456 and retention of only 24.63%.

These results indicate that the statistical significance classifications in Group 1 were particularly sensitive to the inclusion of batch in the statistical design.

The net reduction and retention percentages describe different properties of the results because some genes became significant only after batch adjustment.

#### Agreement between estimated log2 fold changes

In addition to comparing significant gene sets, I calculated Pearson and Spearman correlations between the estimated log2 fold changes obtained under the two statistical designs.

All 19,258 matched genes had finite log2 fold-change estimates in both models for each comparison.

| Comparison | Pearson correlation | Spearman correlation | Direction agreement among shared significant genes |
|---|---:|---:|---:|
| FSHD vs Control | 0.9791 | 0.9754 | 100% |
| Group 1 vs Control | 0.9603 | 0.9650 | 100% |
| Group 2 vs Control | 0.9636 | 0.9568 | 100% |
| Group 3 vs Control | 0.9734 | 0.9795 | 100% |
| Group 4 vs Control | 0.9715 | 0.9667 | 100% |

![Fold-change correlations between statistical designs](../results/step3_de/model_comparison/fold_change_correlations.png)

*Figure 19. Pearson and Spearman correlations between log2 fold-change estimates obtained with and without batch adjustment.*

All five comparisons exhibited strong positive correlations between the estimated log2 fold changes.

Furthermore, every gene classified as statistically significant in both models retained the same direction of expression change.

These observations indicate substantial agreement in the overall direction and relative ordering of estimated expression changes, despite considerable differences in statistical significance classifications.

However, strong correlation does not establish that the estimated fold changes are identical or free from systematic bias.

![Fold-change comparison for FSHD versus Control](../results/step3_de/model_comparison/fold_change_comparison_FSHD_vs_Control.png)

*Figure 20. Comparison of gene-level log2 fold changes between the two statistical designs for FSHD versus Control.*

![Fold-change comparison for Group 1 versus Control](../results/step3_de/model_comparison/fold_change_comparison_G1_vs_Control.png)

*Figure 21. Comparison of gene-level log2 fold changes between the two statistical designs for Group 1 versus Control.*

Changes in statistical significance can arise from changes in estimated effect sizes, standard errors, residual variability, available statistical information and multiple-testing correction.

Therefore, the loss of statistical significance after batch adjustment does not necessarily indicate that the underlying biological effect has disappeared.

#### Treatment of unavailable adjusted p-values

Genes with unavailable adjusted p-values were distinguished from genes with available adjusted p-values that did not satisfy the significance threshold.

| Comparison | Unavailable padj without batch | Unavailable padj with batch |
|---|---:|---:|
| FSHD vs Control | 0 | 38 |
| Group 1 vs Control | 33 | 78 |
| Group 2 vs Control | 33 | 78 |
| Group 3 vs Control | 33 | 78 |
| Group 4 vs Control | 33 | 78 |

The model-specific significant gene sets include genes that were significant in one model but were either nonsignificant or statistically unavailable in the alternative model.

To distinguish these possibilities, I examined the significance transitions separately.

| Comparison | Significant to nonsignificant | Significant to unavailable | Nonsignificant to significant | Unavailable to significant |
|---|---:|---:|---:|---:|
| FSHD vs Control | 3,047 | 12 | 45 | 0 |
| Group 1 vs Control | 2,318 | 56 | 9 | 1 |
| Group 2 vs Control | 177 | 10 | 22 | 8 |
| Group 3 vs Control | 1,899 | 50 | 27 | 2 |
| Group 4 vs Control | 3,649 | 54 | 188 | 6 |

The transitions are reported from the unadjusted model to the batch-adjusted model.

This distinction prevents genes with unavailable statistical results from being incorrectly classified as nonsignificant.

#### Interpretation of the overall FSHD comparison

For FSHD versus Control, the number of significant genes decreased from 6,557 without batch adjustment to 3,543 with batch adjustment.

A total of 3,498 genes were significant in both models, whereas 3,059 were significant only in the unadjusted model and 45 were significant only in the batch-adjusted model.

The net reduction of 45.97% indicates substantial sensitivity of statistical significance classifications to the inclusion of batch.

Nevertheless, the Pearson correlation of 0.9791 and complete direction agreement among shared significant genes indicate that the two models retained considerable agreement in their estimated expression changes.

#### Interpretation of the Group 1 comparison

Group 1 showed the greatest proportional reduction in significant genes after batch adjustment.

The number decreased from 3,150 to 786, corresponding to a net reduction of 75.05%.

Only 776 genes remained significant in both models, representing 24.63% of the significant genes identified without batch adjustment.

The Jaccard similarity of 0.2456 was the lowest among the five comparisons.

These observations indicate that Group 1 differential expression results were particularly sensitive to the statistical design.

Potential explanations include the incomplete overlap between disease groups and sequencing batches, changes in estimated effects and statistical uncertainty, and biological heterogeneity among Group 1 biopsies.

However, these results do not establish that the genes significant only in the unadjusted model were false positives or that their expression differences were entirely caused by batch.

#### Interpretation of the Group 4 comparison

Group 4 retained the largest number and proportion of significant genes after batch adjustment.

Of the 9,615 genes significant without batch adjustment, 5,912 remained significant in both models.

Group 4 exhibited the highest Jaccard similarity (0.6027), the highest significant gene retention (61.49%) and the smallest proportional net reduction (36.50%).

These findings indicate greater agreement between the two statistical designs for Group 4 than for the other subgroup comparisons.

Nevertheless, Group 4 was not evenly distributed across batches, and four of its six samples belonged to batch I, which contained no controls.

Therefore, the greater agreement between models does not eliminate concerns regarding residual confounding or establish independent biological reproducibility.

#### Selection of the primary statistical design

I retained `~ batch + condition` and `~ batch + group` as the primary statistical designs.

This decision was based on the sample metadata and the potential for technical confounding identified during exploratory analysis.

The sequencing batches were unevenly distributed across disease conditions and FSHD subgroups. Controls were present only in batches III and IV, whereas FSHD samples were distributed across all four batches.

Although the additive batch-adjusted models were structurally identifiable and full rank, the incomplete overlap between batches and biological groups limits the separation of technical and biological effects.

Including batch as a covariate provides a means of accounting for systematic batch-associated differences under the assumptions of the fitted models.

The batch-adjusted design was not selected because it produced fewer significant genes or because it provided closer agreement with the published study.

Instead, the selection was based on the potential confounding identified before interpreting the differential expression results.

The unadjusted results were preserved as a sensitivity analysis.

#### Limitations and reproducibility considerations

The comparison between statistical designs measures analytical robustness within the same dataset.

It does not represent independent replication using a separate biological cohort.

Although batch adjustment accounts for recorded batch differences under an additive model, it cannot guarantee complete removal of technical confounding.

Adjustment for age and sex was not possible because these variables were unavailable for control samples.

Furthermore, the FSHD subgroup categories were derived from RNA-seq information, which limits the independence of expression-based comparisons involving these categories.

The Jaccard similarity, significant gene retention, net reduction and fold-change correlations were calculated programmatically using a dedicated model comparison script.

The original differential expression result files were preserved, and no statistical models were refitted during the comparison stage.

All five model comparison validation checks passed.

#### Conclusion

The inclusion of batch substantially influenced the number and identity of statistically significant differentially expressed genes.

Group 1 exhibited the greatest sensitivity to batch adjustment, whereas Group 4 showed the greatest agreement between the two statistical designs.

Despite these differences, all comparisons retained strong positive fold-change correlations and complete direction agreement among shared significant genes.

These findings demonstrate the importance of documenting statistical design choices and evaluating the sensitivity of differential expression results to potential technical confounding.

**Supporting evidence:**

- [Batch assessment script](../scripts/step3_assess_batch_confounding.py)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Differential expression analysis script](../scripts/step3_differential_expression.py)
- [Model comparison script](../scripts/step3_compare_models.py)
- [Model comparison report](../results/step3_de/model_comparison/model_comparison_report.txt)
- [Quantitative model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv)
- [Primary batch-adjusted results](../results/step3_de/with_batch/)
- [Unadjusted sensitivity results](../results/step3_de/without_batch/)
- [Complete model comparison outputs](../results/step3_de/model_comparison/)
- [FSHD significance transitions](../results/step3_de/model_comparison/significance_transitions_FSHD_vs_Control.csv)
- [Group 1 significance transitions](../results/step3_de/model_comparison/significance_transitions_G1_vs_Control.csv)
- [Group 2 significance transitions](../results/step3_de/model_comparison/significance_transitions_G2_vs_Control.csv)
- [Group 3 significance transitions](../results/step3_de/model_comparison/significance_transitions_G3_vs_Control.csv)
- [Group 4 significance transitions](../results/step3_de/model_comparison/significance_transitions_G4_vs_Control.csv)


### Supporting analysis: differential expression of DUX4-associated biomarkers

#### Selection and retention of biomarkers

Four DUX4-associated biomarkers were selected for targeted investigation: LEUTX, KHDC1L, PRAMEF2 and TRIM43.

These genes were examined during the low-expression filtering assessment in Step 2 and were all retained under the selected filtering threshold of at least 10 raw counts in at least nine samples.

| Gene symbol | Ensembl gene identifier |
|---|---|
| LEUTX | ENSG00000213921.6 |
| KHDC1L | ENSG00000256980.4 |
| PRAMEF2 | ENSG00000120952.4 |
| TRIM43 | ENSG00000144015.4 |

The use of Ensembl gene identifiers allowed the biomarkers to be matched consistently across the filtered count matrix and differential expression result files.

#### Primary batch-adjusted biomarker results

The four biomarkers were examined across all five differential expression comparisons using the primary batch-adjusted statistical designs.

Statistical significance was defined as a Benjamini–Hochberg adjusted p-value below 0.05.

The adjusted p-values were obtained from the genome-wide differential expression analyses rather than recalculated using only the four selected biomarkers.

| Comparison | Biomarker | Log2 fold change | Adjusted p-value | Significant |
|---|---|---:|---:|---|
| FSHD vs Control | LEUTX | 4.736291 | 1.858199e-02 | Yes |
| FSHD vs Control | KHDC1L | 5.886585 | 3.380065e-04 | Yes |
| FSHD vs Control | PRAMEF2 | 6.737705 | 1.075171e-03 | Yes |
| FSHD vs Control | TRIM43 | 5.621254 | 3.033792e-03 | Yes |
| Group 1 vs Control | LEUTX | -0.610339 | 8.393543e-01 | No |
| Group 1 vs Control | KHDC1L | -0.228025 | 9.292910e-01 | No |
| Group 1 vs Control | PRAMEF2 | 0.529978 | 8.717070e-01 | No |
| Group 1 vs Control | TRIM43 | 0.796225 | 7.426587e-01 | No |
| Group 2 vs Control | LEUTX | -0.494135 | 9.486542e-01 | No |
| Group 2 vs Control | KHDC1L | 4.060077 | 2.518524e-03 | Yes |
| Group 2 vs Control | PRAMEF2 | 3.364062 | 2.655011e-01 | No |
| Group 2 vs Control | TRIM43 | 2.326545 | 4.462827e-01 | No |
| Group 3 vs Control | LEUTX | 4.718461 | 5.820112e-04 | Yes |
| Group 3 vs Control | KHDC1L | 6.271800 | 5.319720e-10 | Yes |
| Group 3 vs Control | PRAMEF2 | 7.157978 | 5.104013e-06 | Yes |
| Group 3 vs Control | TRIM43 | 5.942371 | 7.851958e-06 | Yes |
| Group 4 vs Control | LEUTX | 8.043366 | 3.015619e-10 | Yes |
| Group 4 vs Control | KHDC1L | 8.486173 | 4.948590e-16 | Yes |
| Group 4 vs Control | PRAMEF2 | 9.517294 | 9.703725e-09 | Yes |
| Group 4 vs Control | TRIM43 | 8.756853 | 1.260800e-08 | Yes |

#### Visualization of biomarker expression changes

![DUX4-associated biomarker log2 fold-change heatmap](../results/step3_de/biomarker_analysis/biomarker_log2fc_heatmap.png)

*Figure 22. Heatmap of estimated log2 fold changes for LEUTX, KHDC1L, PRAMEF2 and TRIM43 across the differential expression comparisons.*

The heatmap provides a visual summary of the magnitude and direction of biomarker expression changes relative to controls.

#### Summary of significant biomarkers

| Comparison | Biomarkers tested | Significant biomarkers | Significant upregulated biomarkers |
|---|---:|---:|---:|
| FSHD vs Control | 4 | 4 | 4 |
| Group 1 vs Control | 4 | 0 | 0 |
| Group 2 vs Control | 4 | 1 | 1 |
| Group 3 vs Control | 4 | 4 | 4 |
| Group 4 vs Control | 4 | 4 | 4 |

Across the five primary comparisons, 13 of the 20 biomarker–contrast pairs were statistically significant.

All 13 significant biomarker–contrast pairs exhibited positive log2 fold changes.

#### Interpretation of the overall FSHD comparison

All four selected DUX4-associated biomarkers were significantly upregulated in the overall FSHD-versus-Control comparison.

The estimated log2 fold changes ranged from 4.736291 for LEUTX to 6.737705 for PRAMEF2.

These findings are consistent with increased DUX4-associated transcriptional activity in FSHD biopsies at the group level.

However, the overall comparison combines FSHD samples with heterogeneous biomarker expression profiles.

Therefore, the overall significant upregulation does not imply that every individual FSHD biopsy exhibited elevated expression of these biomarkers.

#### Interpretation of Group 1

None of the four selected biomarkers was significantly differentially expressed in Group 1 relative to controls.

The estimated log2 fold changes ranged from -0.610339 to 0.796225, and all four adjusted p-values exceeded 0.05.

These results are consistent with limited detectable differential expression of the selected DUX4-associated biomarkers in Group 1.

Nevertheless, the absence of statistically significant differential expression does not establish that the biomarkers were completely unexpressed or that DUX4-associated activity was entirely absent.

Differential expression estimates describe relative expression differences between groups and do not directly measure absolute expression abundance or DUX4 protein activity.

Despite the lack of significant biomarker differential expression, the genome-wide analysis identified 786 significant genes in Group 1, including 736 upregulated and 50 downregulated genes.

This observation motivated further investigation of potential biological, technical and sample-specific explanations.

#### Interpretation of Group 2

KHDC1L was the only selected biomarker that was significantly upregulated in Group 2.

Its estimated log2 fold change was 4.060077, with an adjusted p-value of 2.518524e-03.

PRAMEF2 and TRIM43 exhibited positive estimated log2 fold changes but did not satisfy the adjusted p-value significance threshold.

LEUTX exhibited a small negative estimated log2 fold change and was not statistically significant.

The limited number of significant biomarkers may reflect differences in expression abundance, biological heterogeneity, statistical uncertainty and the relatively small Group 2 sample size.

#### Interpretation of Group 3

All four selected biomarkers were significantly upregulated in Group 3.

The estimated log2 fold changes ranged from 4.718461 for LEUTX to 7.157978 for PRAMEF2.

KHDC1L exhibited the smallest adjusted p-value among the four biomarkers, at 5.319720e-10.

These findings are consistent with substantial detectable DUX4-associated transcriptional activity in Group 3 relative to controls.

#### Interpretation of Group 4

All four selected biomarkers were significantly upregulated in Group 4.

The estimated log2 fold changes ranged from 8.043366 for LEUTX to 9.517294 for PRAMEF2.

Group 4 exhibited the largest estimated positive log2 fold changes for all four biomarkers among the FSHD subgroup comparisons.

KHDC1L exhibited the smallest adjusted p-value among the four biomarkers, at 4.948590e-16.

These results are consistent with extensive DUX4-associated transcriptional differences in Group 4 relative to controls.

However, the larger estimated fold changes in Group 4 compared with Group 3 are descriptive observations. Direct statistical contrasts between Groups 3 and 4 would be required to formally establish differences between these subgroups.

#### Sensitivity of biomarker results to batch adjustment

The four biomarkers were also examined using the unadjusted statistical designs.

| Comparison | Biomarker | Log2 FC without batch | Log2 FC with batch | Significant in both |
|---|---|---:|---:|---|
| FSHD vs Control | LEUTX | 6.319298 | 4.736291 | Yes |
| FSHD vs Control | KHDC1L | 6.990768 | 5.886585 | Yes |
| FSHD vs Control | PRAMEF2 | 7.560339 | 6.737705 | Yes |
| FSHD vs Control | TRIM43 | 7.181552 | 5.621254 | Yes |
| Group 1 vs Control | LEUTX | -0.266119 | -0.610339 | No |
| Group 1 vs Control | KHDC1L | -0.053047 | -0.228025 | No |
| Group 1 vs Control | PRAMEF2 | 0.631554 | 0.529978 | No |
| Group 1 vs Control | TRIM43 | 0.782765 | 0.796225 | No |
| Group 2 vs Control | LEUTX | -0.114244 | -0.494135 | No |
| Group 2 vs Control | KHDC1L | 4.378262 | 4.060077 | Yes |
| Group 2 vs Control | PRAMEF2 | 3.330239 | 3.364062 | No |
| Group 2 vs Control | TRIM43 | 2.325162 | 2.326545 | No |
| Group 3 vs Control | LEUTX | 5.233748 | 4.718461 | Yes |
| Group 3 vs Control | KHDC1L | 6.623187 | 6.271800 | Yes |
| Group 3 vs Control | PRAMEF2 | 7.233451 | 7.157978 | Yes |
| Group 3 vs Control | TRIM43 | 6.000599 | 5.942371 | Yes |
| Group 4 vs Control | LEUTX | 8.509626 | 8.043366 | Yes |
| Group 4 vs Control | KHDC1L | 8.940169 | 8.486173 | Yes |
| Group 4 vs Control | PRAMEF2 | 9.519145 | 9.517294 | Yes |
| Group 4 vs Control | TRIM43 | 9.385617 | 8.756853 | Yes |

All 20 biomarker–contrast pairs retained the same statistical significance classification after batch adjustment.

Thirteen pairs were significant in both statistical designs, while seven pairs were nonsignificant in both designs.

No biomarker–contrast pair changed from significant to nonsignificant or from nonsignificant to significant.

Furthermore, all 20 pairs retained the same direction of estimated expression change.

Although the magnitude of the estimated log2 fold changes was affected by batch adjustment, the overall biomarker significance pattern remained unchanged.

#### Quantitative reproducibility metrics

| Metric | Result |
|---|---:|
| Matched biomarker–contrast pairs | 20 |
| Significant in both statistical designs | 13 |
| Nonsignificant in both statistical designs | 7 |
| Significance classification agreement | 100% |
| Fold-change direction agreement | 100% |
| Jaccard similarity of significant biomarker–contrast pairs | 1.0000 |

These metrics indicate that the significance classifications and fold-change directions of the four selected biomarkers were robust to the inclusion of batch in this dataset.

However, this agreement should not be generalized to all genes, since the genome-wide model comparison revealed substantial differences in significant gene sets.

Furthermore, the biomarker comparison represents analytical robustness within the same dataset rather than independent biological replication.

#### Biological interpretation and potential circularity

The overall biomarker pattern was consistent with heterogeneity in DUX4-associated transcriptional activity among FSHD biopsies.

Group 1 showed no significant differential expression of the selected biomarkers, Group 2 showed significant upregulation of one biomarker, and Groups 3 and 4 showed significant upregulation of all four biomarkers.

However, the FSHD subgroup categories were derived from RNA-seq information associated with DUX4 target gene expression.

Consequently, observing differences in DUX4-associated biomarker expression across these categories is not fully independent of the procedure used to define the groups.

This introduces potential circularity into the biological interpretation.

The observed biomarker patterns should therefore be regarded as a characterization of the existing subgroup classification rather than independent validation of that classification.

In addition, the cross-sectional nature of the dataset does not establish that individual patients progress sequentially from Group 1 to Group 4.

#### Limitations

The selected biomarkers represent only a limited subset of DUX4-associated transcriptional changes.

Their differential expression does not directly measure DUX4 protein abundance, the timing of DUX4 activation or its activity within individual muscle cells.

The absence of statistically significant biomarker differential expression cannot establish the complete absence of DUX4-associated activity.

Bulk RNA sequencing also averages expression across heterogeneous cell populations within each biopsy.

Differences in muscle composition, inflammatory cell infiltration, tissue remodeling and other biological factors may influence the observed expression profiles.

Residual technical confounding and incomplete clinical metadata must also be considered.

#### Reproducibility of the biomarker analysis

The biomarker analysis was performed programmatically using a dedicated Python script.

The script extracted the four selected genes from the differential expression result files for all five contrasts under both statistical designs.

All 40 expected biomarker records were successfully recovered, corresponding to four biomarkers, five comparisons and two statistical designs.

The original differential expression results were preserved, and no additional statistical models were fitted during the biomarker extraction and comparison stage.

#### Conclusion

The selected DUX4-associated biomarkers exhibited substantial differences in differential expression across the FSHD subgroups.

All four biomarkers were significantly upregulated in the overall FSHD comparison and in Groups 3 and 4, whereas only KHDC1L was significant in Group 2 and none was significant in Group 1.

The significance classifications and fold-change directions were unchanged by batch adjustment.

These findings support the presence of heterogeneous DUX4-associated transcriptional profiles within the dataset, while highlighting the need to consider expression-based subgroup definitions, statistical uncertainty and potential residual confounding.

**Supporting evidence:**

- [Step 2 quality control worksheet](step2_qc.md)
- [Biomarker analysis script](../scripts/step3_biomarker_analysis.py)
- [Biomarker analysis report](../results/step3_de/biomarker_analysis/biomarker_analysis_report.txt)
- [Primary batch-adjusted biomarker results](../results/step3_de/biomarker_analysis/biomarkers_primary.csv)
- [Unadjusted biomarker results](../results/step3_de/biomarker_analysis/biomarkers_unadjusted.csv)
- [Biomarker results across both models](../results/step3_de/biomarker_analysis/biomarkers_all_models.csv)
- [Biomarker model comparison](../results/step3_de/biomarker_analysis/biomarker_model_comparison.csv)
- [Biomarker log2 fold-change heatmap](../results/step3_de/biomarker_analysis/biomarker_log2fc_heatmap.png)



### 3. Investigation of differential expression in Group 1

**Question:** Group 1 biopsies show almost no expression of the biomarkers. Count the genes that differ between Group 1 and the controls, and list the explanations you can think of other than the disease.

#### Number of differentially expressed genes

The primary Group 1-versus-Control comparison was performed using the batch-adjusted statistical design `~ batch + group`.

The comparison involved ten Group 1 biopsies and nine control biopsies within the joint model fitted to all 43 samples.

Statistical significance was defined as a Benjamini–Hochberg adjusted p-value below 0.05.

| Metric | Result |
|---|---:|
| Input genes | 19,258 |
| Genes with available adjusted p-values | 19,180 |
| Genes with unavailable adjusted p-values | 78 |
| Significant differentially expressed genes | 786 |
| Significantly upregulated genes | 736 |
| Significantly downregulated genes | 50 |
| Significant genes as a percentage of evaluable genes | 4.10% |
| Upregulated genes as a percentage of significant genes | 93.64% |
| Downregulated genes as a percentage of significant genes | 6.36% |
| Significant selected DUX4-associated biomarkers | 0 of 4 |

Despite the absence of statistically significant differential expression of the four selected DUX4-associated biomarkers, Group 1 exhibited 786 significant genome-wide expression differences relative to controls.

Most of these differences corresponded to positive estimated log2 fold changes.

#### Expression of the selected DUX4-associated biomarkers

| Biomarker | Log2 fold change | Adjusted p-value | Significant |
|---|---:|---:|---|
| LEUTX | -0.610339 | 0.8393543 | No |
| KHDC1L | -0.228025 | 0.9292910 | No |
| PRAMEF2 | 0.529978 | 0.8717070 | No |
| TRIM43 | 0.796225 | 0.7426587 | No |

None of the four biomarkers satisfied the selected significance threshold.

The estimated fold changes were also considerably smaller than those observed for the same biomarkers in Groups 3 and 4.

These results are consistent with limited detectable differential expression of the selected DUX4-associated biomarkers in Group 1.

However, the absence of statistically significant differential expression does not demonstrate that these genes were completely unexpressed or that DUX4-associated transcriptional activity was entirely absent.

#### Most statistically significant genes in Group 1

To investigate the nature of the observed expression differences, I examined the ten genes with the smallest adjusted p-values in the primary Group 1-versus-Control comparison.

| Rank | Gene | Log2 fold change | Adjusted p-value |
|---:|---|---:|---:|
| 1 | COMP | 7.370236 | 7.192192e-07 |
| 2 | PRG4 | 4.889094 | 2.970939e-05 |
| 3 | TNMD | 5.093516 | 2.249991e-04 |
| 4 | EPB41L3 | 1.645218 | 3.533459e-04 |
| 5 | PLA2G2A | 5.061084 | 9.936836e-04 |
| 6 | TNC | 2.639790 | 1.370688e-03 |
| 7 | CTGF | 2.041700 | 1.889771e-03 |
| 8 | SNCA | 3.109352 | 1.889771e-03 |
| 9 | ADAM12 | 3.411129 | 2.443347e-03 |
| 10 | CDKN1A | 2.329190 | 3.702847e-03 |

All ten genes were significantly upregulated in Group 1 relative to controls.

Several highly ranked genes, including COMP, PRG4, TNMD, TNC, CTGF and ADAM12, are associated with extracellular matrix biology, connective tissue organization or tissue remodeling.

PLA2G2A is associated with inflammatory processes, while CDKN1A is involved in cell-cycle regulation and cellular stress responses.

These observations suggest that the transcriptomic differences in Group 1 may involve biological processes beyond the detectable differential expression of the four selected DUX4-associated biomarkers.

However, these functional interpretations are based on general gene annotations and do not constitute a formal pathway enrichment analysis.

Eight of the ten most statistically significant Group 1 genes also appeared among the ten most statistically significant genes in the overall FSHD-versus-Control comparison.

These shared genes were COMP, PRG4, TNMD, EPB41L3, PLA2G2A, TNC, CTGF and CDKN1A.

This overlap suggests some consistency between the two comparisons, although it does not represent independent replication because Group 1 samples contribute to the overall FSHD comparison and both analyses use the same controls.

#### Potential explanations for the observed differential expression

Several biological, technical and statistical factors could contribute to the expression differences between Group 1 and controls.

##### 1. Differences in tissue composition

Bulk RNA sequencing measures average gene expression across the different cell populations present within a biopsy.

Differences in the proportions of muscle fibers, fibroblasts, adipocytes, immune cells and other cell populations could therefore produce substantial expression differences.

For example, an increased proportion of connective tissue-associated cells could contribute to the elevated expression of extracellular matrix-associated genes.

Such differences may reflect biopsy sampling variability, tissue composition or disease-associated tissue changes rather than direct transcriptional regulation by DUX4.

Cell-type composition was not directly estimated in this analysis, so this explanation remains a hypothesis.

##### 2. Muscle degeneration, regeneration and tissue remodeling

Muscle tissue may undergo structural remodeling and regenerative responses that influence gene expression independently of the current detectable expression of the selected DUX4-associated biomarkers.

The presence of genes such as COMP, PRG4, TNC, CTGF and ADAM12 among the highly ranked Group 1 genes is compatible with this possibility.

However, these processes may themselves be downstream consequences of FSHD and should not automatically be interpreted as unrelated to the disease.

##### 3. Inflammation and cellular stress

Differences in inflammatory activity or cellular stress could contribute to the observed transcriptomic differences.

The significant upregulation of genes such as PLA2G2A and CDKN1A provides a basis for considering these possibilities.

Inflammation and stress responses may arise from disease-associated pathology, other physiological conditions or differences in biopsy composition.

The available differential expression results do not establish which of these explanations is responsible.

##### 4. Anatomical and biopsy sampling variability

Muscle biopsies may differ in anatomical origin, local tissue composition, fiber-type distribution and the extent of tissue remodeling.

Even samples classified as the same general tissue type may exhibit substantial transcriptomic heterogeneity.

Although the recorded tissue category was muscle biopsy for all samples, this broad annotation does not establish that the biopsies were anatomically or compositionally identical.

Unmeasured differences in biopsy characteristics could therefore contribute to the observed differential expression.

##### 5. Sequencing batch effects

The sample metadata revealed an uneven distribution of FSHD and control samples across sequencing batches.

The distribution of Group 1 and control samples was as follows:

| Batch | Control | Group 1 |
|---|---:|---:|
| I | 0 | 0 |
| II | 0 | 2 |
| III | 6 | 4 |
| IV | 3 | 4 |
| Total | 9 | 10 |

Two Group 1 samples belonged to batch II, which contained no control samples.

This incomplete overlap limits the ability to distinguish biological differences from technical batch-associated differences.

The unadjusted Group 1 comparison identified 3,150 significant genes, whereas the batch-adjusted comparison identified 786.

| Metric | Result |
|---|---:|
| Significant genes without batch adjustment | 3,150 |
| Significant genes with batch adjustment | 786 |
| Significant in both models | 776 |
| Significant only without batch adjustment | 2,374 |
| Significant only with batch adjustment | 10 |
| Net reduction in significant gene count | 75.05% |
| Jaccard similarity | 0.2456 |
| Significant gene retention | 24.63% |

These results provide direct evidence that Group 1 significance classifications were highly sensitive to the statistical design.

Although batch adjustment was included in the primary model, residual technical confounding cannot be excluded.

The reduction in significant genes does not demonstrate that all genes losing significance were false positives or that batch was the sole cause of the original expression differences.

##### 6. Age, sex and other unavailable covariates

Age and sex can influence skeletal muscle gene expression.

However, these variables were unavailable for the nine control samples in the deposited metadata.

Consequently, adjustment for age and sex was not possible while retaining the control group.

Other potentially relevant characteristics, such as physical activity, medication use, additional health conditions and individual physiological differences, were not evaluated in the fitted models.

Differences in these characteristics could contribute to the observed transcriptomic variation.

Their actual influence cannot be established from the available metadata.

##### 7. Technical variability in sample preparation and sequencing

Differences in RNA extraction, RNA integrity, library preparation, sequencing depth or other sample-processing characteristics may influence measured gene expression.

The quality control analysis identified variation in sequencing library sizes across samples.

However, the available gene count matrix does not provide a complete assessment of raw sequencing quality or every sample-processing characteristic.

Although PyDESeq2 normalization and batch adjustment account for certain sources of technical variation, they cannot guarantee the removal of all technical effects.

##### 8. Influential samples and within-group heterogeneity

The exploratory PCA identified two particularly extreme FSHD samples:

- Sample 32-0016 (GSM3186709), batch IV.
- Sample 01-0037 (GSM3186676), batch II.

Both samples belonged to Group 1.

Their unusual transcriptomic profiles could influence the estimated group-level expression differences, normalization, dispersion estimates and statistical significance classifications.

However, neither sample showed sufficient evidence of technical failure to justify automatic exclusion from the primary analysis.

Both were therefore retained in the primary dataset.

A separate sensitivity analysis was performed to investigate the influence of temporarily excluding these two samples.

##### 9. Limited and potentially intermittent DUX4-associated activity

DUX4-associated transcriptional activity may be heterogeneous across muscle cells and biopsies.

A bulk RNA-seq measurement provides a snapshot of average expression at the time of biopsy.

Consequently, low detectable expression of selected biomarkers does not exclude previous, localized or intermittent DUX4-associated activity.

The four selected biomarkers also represent only a limited subset of DUX4-associated transcriptional changes.

This possibility is an alternative explanation to the assumption that Group 1 has no DUX4-associated activity, rather than an explanation independent of FSHD itself.

##### 10. Statistical uncertainty and expression-based subgroup definitions

The Group 1 comparison involved ten FSHD biopsies and nine controls.

Sample size, within-group variability, expression abundance and uncertainty in estimated fold changes can influence statistical significance.

Furthermore, the FSHD subgroup categories were derived from RNA-seq information associated with DUX4 target gene expression.

The absence of significant differential expression of the selected biomarkers in Group 1 is therefore not entirely independent of the procedure used to define the subgroup.

This potential circularity must be considered when interpreting differences between the FSHD subgroups.

#### Distinguishing observations from hypotheses

| Potential explanation | Evidence available in this analysis | Interpretation |
|---|---|---|
| Batch effects | Uneven batch distribution and substantial changes after batch adjustment | Direct evidence of analytical sensitivity to batch adjustment |
| Influential samples | Two extreme PCA samples belonging to Group 1 | Direct evidence of unusual transcriptomic profiles; influence assessed separately |
| Tissue remodeling | Several highly ranked extracellular matrix-associated genes | Biological hypothesis |
| Inflammation and cellular stress | Highly ranked PLA2G2A and CDKN1A | Biological hypothesis |
| Differences in cellular composition | Bulk RNA-seq measurements | Plausible but not directly quantified |
| Anatomical biopsy differences | Broad muscle biopsy annotation | Potential unmeasured source of variability |
| Age and sex differences | Missing control metadata | Potential residual confounding |
| Other technical variability | Incomplete raw sequencing quality information | Cannot be excluded |
| Intermittent DUX4-associated activity | Limited selected biomarker panel and cross-sectional sampling | Biological possibility, not directly demonstrated |

The strongest direct evidence obtained from the current analysis concerns sensitivity to batch adjustment and the presence of two unusual Group 1 samples.

The remaining explanations are plausible hypotheses that would require additional clinical information, cell-type composition analysis, experimental validation or independent datasets.

#### Conclusion

The primary batch-adjusted analysis identified 786 significant differentially expressed genes between Group 1 and controls, including 736 upregulated and 50 downregulated genes.

None of the four selected DUX4-associated biomarkers was significantly differentially expressed.

The highly ranked Group 1 genes suggest potential involvement of tissue remodeling, extracellular matrix organization, inflammatory processes and cellular stress.

However, the substantial reduction in significant genes after batch adjustment demonstrates that the results are sensitive to the statistical design.

Differences in tissue composition, anatomical sampling, demographic characteristics, technical variability and influential samples may also contribute to the observed expression differences.

The 786 significant genes should therefore not be interpreted as definitive evidence of a purely DUX4-independent disease mechanism.

Instead, the results indicate detectable transcriptomic differences whose biological and technical origins cannot be fully separated using the available data.

**Supporting evidence:**

- [Complete primary Group 1 differential expression results](../results/step3_de/with_batch/de_G1_vs_Control.csv)
- [Significant Group 1 genes](../results/step3_de/with_batch/significant_G1_vs_Control.csv)
- [Top 10 Group 1 genes](../results/step3_de/with_batch/top10_G1_vs_Control.csv)
- [Group 1 MA plot](../results/step3_de/with_batch/ma_G1_vs_Control.png)
- [Group 1 volcano plot](../results/step3_de/with_batch/volcano_G1_vs_Control.png)
- [Group 1 raw p-value histogram](../results/step3_de/with_batch/pvalue_histogram_G1_vs_Control.png)
- [Primary biomarker results](../results/step3_de/biomarker_analysis/biomarkers_primary.csv)
- [Batch and group distribution](../results/step3_de/batch_assessment/group_by_batch.csv)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv)
- [Step 2 potential PCA outliers](../results/step2_qc/potential_outliers.csv)
- [Group 1 outlier sensitivity report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt)


### Supporting sensitivity analysis: influence of extreme PCA samples on Group 1 differential expression

#### Objective

The exploratory PCA performed during Step 2 identified two particularly extreme FSHD samples.

Both samples belonged to Group 1, raising the possibility that their unusual transcriptomic profiles could influence the differential expression results obtained for this subgroup.

I therefore performed a sensitivity analysis to assess how the Group 1-versus-Control results changed when these two samples were temporarily excluded.

The objective was to quantify the influence of sample composition on the differential expression results, rather than to identify a sample exclusion strategy that produced a preferred biological conclusion.

#### Identification of the investigated samples

| Characteristic | Sample 32-0016 | Sample 01-0037 |
|---|---|---|
| GEO accession | GSM3186709 | GSM3186676 |
| Condition | FSHD | FSHD |
| RNA-seq group | Group 1 | Group 1 |
| Sequencing batch | IV | II |
| Age | 59 | 61 |
| Sex | Male | Male |
| PC1 score | 133.972 | 122.777 |
| PC2 score | -52.683 | -65.362 |
| Distance from the PCA origin in the PC1-PC2 plane | 143.959 | 139.092 |
| Library size (million counts) | 19.98 | 25.86 |
| Detected genes | 23,528 | 22,591 |

Both samples exhibited particularly extreme positions in the PCA score plot.

Although their library sizes were relatively low compared with the dataset median, both samples retained substantial numbers of detected genes.

The available quality control information did not establish that either sample represented a technical failure.

Consequently, both samples were retained in the primary analysis and excluded only temporarily for this sensitivity assessment.

#### Statistical design and reproducibility

The primary Group 1-versus-Control comparison was obtained from the batch-adjusted joint model fitted to all 43 samples:

`~ batch + group`

For the sensitivity analysis, samples 32-0016 and 01-0037 were temporarily removed from the count matrix and corresponding metadata.

The reduced dataset contained 41 samples, including eight Group 1 biopsies and nine controls.

The original filtered universe of 19,258 genes was preserved to allow direct gene-level comparisons between the primary and reduced analyses.

Low-expression filtering was not repeated after sample exclusion.

The same batch-adjusted statistical formula was used, and the joint model was refitted using PyDESeq2 version 0.5.4.

The following statistical settings were retained:

- Control as the reference group.
- Benjamini–Hochberg adjusted p-value threshold of 0.05.
- No additional absolute log2 fold-change threshold.
- Cook's distance-based outlier handling and filtering.
- Independent filtering.
- No log2 fold-change shrinkage.

Normalization and dispersion estimation were repeated as part of fitting the reduced dataset.

Only the Group 1-versus-Control contrast was extracted for this sensitivity analysis.

The primary differential expression results were preserved without modification.

#### Sample distribution after temporary exclusion

| Batch | Control | Group 1 | Group 2 | Group 3 | Group 4 |
|---|---:|---:|---:|---:|---:|
| I | 0 | 0 | 0 | 1 | 4 |
| II | 0 | 1 | 1 | 2 | 0 |
| III | 6 | 4 | 4 | 6 | 2 |
| IV | 3 | 3 | 0 | 4 | 0 |
| Total | 9 | 8 | 5 | 13 | 6 |

The reduced design matrix retained full rank, with eight independent model columns.

Therefore, the selected additive batch-adjusted model remained structurally identifiable after the temporary sample exclusions.

Nevertheless, incomplete overlap between biological groups and sequencing batches remained present.

#### Comparison of differential expression results

| Metric | Primary analysis | Reduced analysis |
|---|---:|---:|
| Total samples | 43 | 41 |
| Group 1 samples | 10 | 8 |
| Control samples | 9 | 9 |
| Input genes | 19,258 | 19,258 |
| Genes with available raw p-values | 19,180 | 19,228 |
| Genes with available adjusted p-values | 19,180 | 19,228 |
| Genes with unavailable adjusted p-values | 78 | 30 |
| Significant genes | 786 | 19 |
| Significantly upregulated genes | 736 | 19 |
| Significantly downregulated genes | 50 | 0 |
| Significant selected biomarkers | 0 of 4 | 0 of 4 |
| Design matrix rank | 8 of 8 | 8 of 8 |

![Group 1 significant gene counts before and after temporary sample exclusion](../results/step3_de/outlier_sensitivity/outlier_significant_gene_counts.png)

*Figure 23. Comparison of significant Group 1 genes between the primary analysis and the reduced analysis excluding two extreme PCA samples.*

The number of significant genes decreased from 786 to 19 after temporary exclusion of the two samples.

This corresponds to a net reduction of 767 significant genes, or 97.58%.

The two excluded samples represented 20% of the original Group 1 sample size and approximately 4.65% of the complete dataset.

The magnitude of the reduction indicates that Group 1 differential expression significance classifications were highly sensitive to sample composition.

However, this observation does not establish that the original significant genes were false positives or that the excluded samples were technically invalid.

#### Overlap between significant gene sets

All 19,258 Ensembl gene identifiers were successfully matched between the primary and reduced analyses.

| Metric | Result |
|---|---:|
| Significant in the primary analysis | 786 |
| Significant in the reduced analysis | 19 |
| Significant in both analyses | 18 |
| Significant only in the primary analysis | 768 |
| Significant only in the reduced analysis | 1 |
| Significant in either analysis | 787 |
| Jaccard similarity | 0.022872 |
| Primary significant gene retention | 2.290076% |
| Reduced significant genes also significant in the primary analysis | 94.74% |
| Net reduction in significant genes | 97.58% |

The Jaccard similarity was calculated as:

Jaccard similarity = 18 / 787 = 0.022872.

The primary significant gene retention was calculated as:

Retention = 100 × 18 / 786 = 2.290076%.

Only approximately 2.29% of the genes significant in the primary analysis remained significant after excluding the two samples.

Conversely, 18 of the 19 significant genes in the reduced analysis were also significant in the primary analysis.

These observations indicate very limited retention of the original significant gene set, although most genes remaining significant in the reduced analysis were already identified in the primary analysis.

#### Significance transitions

Genes with unavailable adjusted p-values were distinguished from genes with available adjusted p-values that did not satisfy the significance threshold.

| Primary classification | Reduced nonsignificant | Reduced significant | Reduced unavailable |
|---|---:|---:|---:|
| Nonsignificant | 18,392 | 1 | 1 |
| Significant | 765 | 18 | 3 |
| Unavailable | 52 | 0 | 26 |

Among the 768 genes significant only in the primary analysis, 765 became nonsignificant and three had unavailable adjusted p-values in the reduced analysis.

One gene that was nonsignificant in the primary analysis became significant in the reduced analysis.

These transitions demonstrate that temporary sample exclusion affected both statistical significance and the availability of adjusted p-values.

#### Agreement between estimated log2 fold changes

I calculated Pearson and Spearman correlations between the estimated log2 fold changes from the primary and reduced analyses.

All 19,258 matched genes had finite log2 fold-change estimates in both analyses.

| Metric | Result |
|---|---:|
| Matched finite log2 fold-change pairs | 19,258 |
| Pearson correlation | 0.883933 |
| Spearman correlation | 0.856274 |
| Shared significant genes | 18 |
| Shared significant genes with the same direction | 18 |
| Direction agreement among shared significant genes | 100% |

![Group 1 fold-change comparison before and after temporary sample exclusion](../results/step3_de/outlier_sensitivity/outlier_fold_change_comparison.png)

*Figure 24. Comparison of estimated log2 fold changes between the primary and reduced Group 1 analyses.*

Despite the substantial reduction in significant gene counts, the estimated log2 fold changes retained strong positive correlations.

All 18 genes significant in both analyses retained the same direction of expression change.

Nevertheless, the correlations were lower than those observed when comparing the batch-adjusted and unadjusted models using all 43 samples.

The fold-change comparison also showed that many positive expression change estimates were attenuated after temporary sample exclusion.

Strong positive correlation does not imply identical effect sizes or statistical uncertainty.

#### Assessment of the reduced raw p-value histogram

![Reduced Group 1 raw p-value histogram](../results/step3_de/outlier_sensitivity/outlier_reduced_pvalue_histogram.png)

*Figure 25. Distribution of raw p-values for the Group 1-versus-Control comparison after temporary exclusion of the two extreme PCA samples.*

The reduced analysis retained an accumulation of small raw p-values followed by a comparatively flatter distribution at larger p-values.

However, the accumulation near zero was considerably weaker than in the primary Group 1 analysis.

The first histogram bin contained approximately 1,100 genes in the reduced analysis, compared with approximately 2,700 genes in the primary analysis.

These frequencies are approximate visual estimates rather than exact computational bin counts.

The weaker accumulation of small p-values was consistent with the substantial reduction in the number of genes satisfying the adjusted p-value significance threshold.

However, the histogram does not independently establish that the reduced statistical model is more biologically accurate than the primary model.

#### Sensitivity of the selected DUX4-associated biomarkers

The four selected DUX4-associated biomarkers were examined before and after temporary sample exclusion.

| Biomarker | Primary log2 FC | Primary padj | Reduced log2 FC | Reduced padj |
|---|---:|---:|---:|---:|
| LEUTX | -0.610339 | 0.8393543 | -0.436869 | 0.942541 |
| KHDC1L | -0.228025 | 0.9292910 | 0.080156 | 0.988297 |
| PRAMEF2 | 0.529978 | 0.8717070 | 0.756157 | 0.895926 |
| TRIM43 | 0.796225 | 0.7426587 | 0.254614 | 0.966374 |

None of the four biomarkers was statistically significant in either analysis.

Therefore, the significance classification agreement for the selected biomarkers was 100%.

Three of the four biomarkers retained the same estimated fold-change direction.

KHDC1L changed from a small negative estimated log2 fold change to a small positive estimate, but remained statistically nonsignificant.

The biomarker significance pattern was therefore unchanged despite the substantial sensitivity of genome-wide differential expression results to sample exclusion.

This observation does not establish that DUX4-associated transcriptional activity was entirely absent in Group 1.

#### Most statistically significant genes in the reduced analysis

| Rank | Gene | Log2 fold change | Adjusted p-value |
|---:|---|---:|---:|
| 1 | MYH8 | 3.379760 | 0.007877 |
| 2 | SNCA | 3.028906 | 0.022071 |
| 3 | EPB41L3 | 1.282432 | 0.022071 |
| 4 | PRG4 | 3.445055 | 0.022071 |
| 5 | COMP | 4.281200 | 0.022071 |
| 6 | SAA1 | 5.014916 | 0.022071 |
| 7 | TJP3 | 2.906648 | 0.022071 |
| 8 | MYL4 | 2.888905 | 0.022071 |
| 9 | GPR37 | 2.114590 | 0.023576 |
| 10 | SERP2 | 1.356932 | 0.023576 |

Four genes appeared among the ten most statistically significant genes in both the primary and reduced Group 1 analyses:

- COMP.
- PRG4.
- EPB41L3.
- SNCA.

The Jaccard similarity between the two top-ten gene sets was 4 / 16 = 0.25.

The reduced results continued to include genes associated with extracellular matrix biology, muscle-associated processes and inflammatory responses.

For example, MYH8 is associated with developmental and regenerating muscle expression, while SAA1 is associated with acute-phase inflammatory responses.

These functional associations provide potential biological hypotheses but do not constitute a formal pathway enrichment analysis.

#### Comparison of analytical sensitivity assessments

The Group 1 results were evaluated using two complementary sensitivity analyses.

The first compared statistical designs with and without batch adjustment.

The second compared the primary batch-adjusted analysis with a reduced batch-adjusted analysis excluding the two extreme PCA samples.

| Reproducibility metric | Batch-adjustment sensitivity | Sample-exclusion sensitivity |
|---|---:|---:|
| Initial significant gene count | 3,150 | 786 |
| Alternative significant gene count | 786 | 19 |
| Shared significant genes | 776 | 18 |
| Jaccard similarity | 0.245570 | 0.022872 |
| Significant gene retention | 24.63% | 2.29% |
| Net reduction in significant genes | 75.05% | 97.58% |
| Pearson fold-change correlation | 0.960281 | 0.883933 |
| Spearman fold-change correlation | 0.965019 | 0.856274 |
| Direction agreement among shared significant genes | 100% | 100% |
| Selected biomarker significance agreement | 100% | 100% |

Both sensitivity analyses demonstrated substantial changes in Group 1 statistical significance classifications.

The sample-exclusion analysis exhibited lower significant gene overlap and lower fold-change correlations than the batch-adjustment analysis.

These metrics were calculated programmatically and provide quantitative evidence of the analytical sensitivity of the Group 1 results.

However, the two sensitivity analyses represent different analytical perturbations and should not be interpreted as a formal decomposition of the causes of transcriptomic variability.

#### Interpretation of the substantial reduction in significant genes

Several factors may contribute to the reduction from 786 to 19 significant genes:

1. Removal of samples with particularly unusual transcriptomic profiles.
2. Reduction in the Group 1 sample size from ten to eight.
3. Changes in statistical power and uncertainty.
4. Changes in normalization and dispersion estimates following model refitting.
5. Changes in the biological composition of the analyzed Group 1 samples.
6. Changes in the representation of Group 1 across sequencing batches.
7. Changes in multiple-testing correction and the availability of adjusted p-values.

Because both samples were removed simultaneously, the analysis does not establish the individual contribution of either sample.

The substantial reduction cannot be attributed exclusively to technical artifacts, biological heterogeneity or reduced statistical power.

The two excluded samples may represent genuine biological variation within Group 1.

Consequently, the reduced analysis should not automatically be considered more accurate simply because it identified fewer significant genes.

#### Decision regarding the primary dataset

I decided to retain all 43 samples in the primary differential expression analysis.

This decision was based on the absence of sufficient evidence that the two extreme PCA samples represented technical failures.

An extreme PCA position alone was not considered an adequate justification for permanent sample exclusion.

Removing samples solely because their inclusion produces unexpected or extensive differential expression could introduce selection bias.

The reduced analysis was therefore retained as a separate sensitivity assessment rather than replacing the primary results.

Both analyses were preserved to ensure transparency and reproducibility.

#### Limitations

The sensitivity analysis was performed using the same dataset and does not constitute independent biological replication.

The two samples were excluded simultaneously, and separate single-sample exclusion analyses were not performed.

The original filtered gene universe was preserved, so the analysis assessed sensitivity to sample exclusion without introducing an additional gene-filtering decision.

The available gene count matrix and metadata did not allow complete assessment of all potential technical quality problems.

The analysis also could not fully account for differences in age, sex, anatomical biopsy characteristics or cellular composition.

Therefore, the biological and technical causes of the observed sample sensitivity cannot be conclusively separated.

#### Conclusion

The primary batch-adjusted Group 1-versus-Control analysis identified 786 significant differentially expressed genes.

After temporarily excluding two extreme PCA samples belonging to Group 1, the number decreased to 19, corresponding to a net reduction of 97.58%.

Only 18 genes were significant in both analyses, yielding a Jaccard similarity of 0.022872 and a primary significant gene retention of 2.29%.

Nevertheless, the estimated log2 fold changes retained strong positive correlations, and all shared significant genes retained the same direction of expression change.

None of the four selected DUX4-associated biomarkers was significant in either analysis.

These results demonstrate substantial sensitivity of Group 1 differential expression significance classifications to sample composition.

The findings emphasize the importance of exploratory quality control, transparent sample inclusion decisions and quantitative sensitivity analyses.

All 43 samples were retained in the primary analysis, while the reduced analysis was preserved as supporting evidence of analytical uncertainty.

**Supporting evidence:**

- [Step 2 quality control worksheet](step2_qc.md)
- [Step 2 potential PCA outliers](../results/step2_qc/potential_outliers.csv)
- [Outlier sensitivity analysis script](../scripts/step3_outlier_sensitivity.py)
- [Outlier sensitivity analysis report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt)
- [Excluded sample information](../results/step3_de/outlier_sensitivity/excluded_samples.csv)
- [Original batch and group distribution](../results/step3_de/outlier_sensitivity/original_batch_group_distribution.csv)
- [Reduced batch and group distribution](../results/step3_de/outlier_sensitivity/reduced_batch_group_distribution.csv)
- [Reduced design matrix](../results/step3_de/outlier_sensitivity/reduced_design_matrix.csv)
- [Outlier sensitivity summary](../results/step3_de/outlier_sensitivity/outlier_sensitivity_summary.csv)
- [Quantitative overlap metrics](../results/step3_de/outlier_sensitivity/outlier_overlap_metrics.csv)
- [Complete reduced Group 1 differential expression results](../results/step3_de/outlier_sensitivity/de_G1_vs_Control_reduced.csv)
- [Gene-level comparison](../results/step3_de/outlier_sensitivity/gene_comparison_G1.csv)
- [Significance transitions](../results/step3_de/outlier_sensitivity/significance_transitions.csv)
- [Shared significant genes](../results/step3_de/outlier_sensitivity/significant_shared.csv)
- [Significant genes in the primary analysis only](../results/step3_de/outlier_sensitivity/significant_primary_only.csv)
- [Significant genes in the reduced analysis only](../results/step3_de/outlier_sensitivity/significant_reduced_only.csv)
- [Biomarker sensitivity comparison](../results/step3_de/outlier_sensitivity/biomarker_outlier_comparison.csv)
- [Top 10 genes in the reduced analysis](../results/step3_de/outlier_sensitivity/top10_G1_reduced.csv)
- [Complete primary Group 1 results](../results/step3_de/with_batch/de_G1_vs_Control.csv)




## Decisions I made

### 1. Selection of the input count matrix

I selected the filtered raw gene count matrix generated during Step 2:

`data/processed/counts_filtered.csv`

The original dataset contained 27,506 genes and 43 samples.

Following low-expression filtering, 19,258 genes were retained, corresponding to approximately 70.01% of the original gene universe.

I used raw integer counts rather than CPM, log-transformed CPM, FPKM or previously normalized expression values because PyDESeq2 models count data using a negative binomial distribution and performs its own normalization and dispersion estimation.

Before fitting the differential expression models, I validated the input matrix and associated metadata.

All 27 input validation checks passed.

The validated count matrix contained no missing, negative, nonfinite or fractional count values.

Sample identifiers were aligned with the corresponding metadata, and the count matrix was transposed to the sample-by-gene orientation required by PyDESeq2.

This decision reduced the risk of inappropriate input transformations and sample alignment errors.

### 2. Selection of the low-expression filtering threshold

I retained genes with at least 10 raw counts in at least nine samples.

This threshold was selected during Step 2 after evaluating three alternative minimum count thresholds.

| Minimum count threshold | Minimum number of samples | Genes retained | Percentage retained |
|---:|---:|---:|---:|
| 5 | 9 | 21,606 | 78.55% |
| 10 | 9 | 19,258 | 70.01% |
| 20 | 9 | 17,255 | 62.73% |

The selected threshold provided a compromise between removing low-information genes and preserving potentially relevant biological signals.

All four selected DUX4-associated biomarkers were retained at thresholds of five and ten counts.

However, LEUTX was not retained at the threshold of 20 counts.

I therefore selected the intermediate threshold of ten counts.

This decision was based on exploratory filtering sensitivity and biomarker retention rather than attempting to maximize the number of statistically significant genes or reproduce a preferred published result.

I acknowledge that the selected threshold may exclude genes expressed predominantly in small subgroups or in a limited number of biopsies.

Alternative filtering strategies could therefore produce different differential expression results.

### 3. Retention of all 43 samples in the primary analysis

I retained all 43 samples in the primary differential expression analysis, including 34 FSHD biopsies and nine controls.

The exploratory PCA identified two particularly extreme FSHD samples:

- Sample 32-0016 (GSM3186709).
- Sample 01-0037 (GSM3186676).

Both samples belonged to Group 1.

Although these samples exhibited unusual transcriptomic profiles and relatively low library sizes, both retained substantial numbers of detected genes.

The available quality control information did not provide sufficient evidence that either sample represented a technical failure.

I therefore decided that an extreme PCA position alone was not an adequate justification for permanent sample exclusion.

This decision was intended to preserve potentially meaningful biological heterogeneity and reduce the risk of selection bias.

The influence of these samples was evaluated separately through a sensitivity analysis.

### 4. Selection of the statistical software and modeling framework

I performed differential expression analysis using PyDESeq2 version 0.5.4.

PyDESeq2 provides a Python implementation of the DESeq2 statistical framework for RNA-seq count data.

The analysis included normalization, dispersion estimation, negative binomial generalized linear model fitting and Wald statistical testing.

I retained the same software version and principal statistical settings across the primary and sensitivity analyses.

This decision improved comparability between the alternative statistical designs.

However, differences between software implementations, versions, normalization procedures and statistical defaults may affect the exact numerical results.

Consequently, identical results to the original published study were not assumed.

### 5. Selection of the primary statistical design

I evaluated four statistical formulas.

| Analysis | Unadjusted design | Batch-adjusted design |
|---|---|---|
| Overall FSHD versus Control | `~ condition` | `~ batch + condition` |
| FSHD subgroup comparisons | `~ group` | `~ batch + group` |

All four statistical design matrices were full rank.

The exploratory metadata assessment revealed an uneven distribution of FSHD and control samples across sequencing batches.

Controls were present only in batches III and IV, whereas FSHD samples were distributed across all four batches.

I therefore selected the following primary statistical designs:

- `~ batch + condition` for the overall FSHD-versus-Control comparison.
- `~ batch + group` for the four FSHD subgroup comparisons.

This decision was based on the potential for technical confounding identified during exploratory analysis.

The batch-adjusted designs were not selected because they produced fewer significant genes or because they provided closer agreement with the published study.

Although batch adjustment accounts for recorded batch-associated differences under the assumptions of the fitted models, incomplete overlap between biological groups and batches limits the separation of technical and biological effects.

Full design matrix rank establishes structural identifiability but does not guarantee precise estimation or complete removal of confounding.

### 6. Selection and exclusion of additional covariates

I examined the available technical, demographic and pathological metadata before selecting the statistical design.

Sequencing batch was included because it exhibited variation across samples and an uneven distribution across biological groups.

The recorded sequencing instrument and general tissue category were not included because they did not exhibit variation across the dataset.

Age and sex were considered potentially relevant biological covariates.

However, these variables were unavailable for the nine control samples.

Including them through complete-case analysis would have removed the control group and prevented the intended comparisons.

I did not impute these missing values because there was insufficient information to support reliable imputation for the controls.

MRI characteristics, pathological measurements and RNA-seq-derived scores were not included as routine adjustment covariates.

These variables were unavailable for controls and could also represent downstream disease-associated characteristics rather than independent confounders.

Adjustment for expression-derived scores could introduce circularity or remove biological variation relevant to the intended comparisons.

Consequently, the primary statistical models were restricted to the biological grouping variable and sequencing batch.

Residual confounding from unavailable or unmeasured covariates remains an important limitation.

### 7. Selection of the reference category and subgroup modeling strategy

I selected Control as the reference category for all differential expression contrasts.

Positive estimated log2 fold changes therefore indicate higher expression in the FSHD condition or subgroup relative to controls.

Negative estimated log2 fold changes indicate lower expression relative to controls.

For the subgroup analysis, I fitted a joint model containing all five categories:

| Category | Number of samples |
|---|---:|
| Control | 9 |
| Group 1 | 10 |
| Group 2 | 5 |
| Group 3 | 13 |
| Group 4 | 6 |
| Total | 43 |

The four subgroup-versus-Control contrasts were extracted from this joint model.

This approach allowed normalization, dispersion estimation and batch adjustment to be performed within a common statistical framework.

The four contrasts were not fitted as separate two-group datasets.

Nevertheless, unequal subgroup sizes and differences in within-group variability may affect statistical power and uncertainty.

Differences in significant gene counts between subgroups should therefore not be interpreted directly as quantitative measures of disease severity.

### 8. Selection of the statistical significance threshold

I defined statistical significance as a Benjamini–Hochberg adjusted p-value below 0.05.

This threshold was applied consistently across the primary and sensitivity analyses.

Multiple-testing correction was necessary because thousands of genes were tested simultaneously.

No additional minimum absolute log2 fold-change threshold was applied.

This decision allowed statistical significance and estimated biological effect size to be evaluated separately.

However, a statistically significant expression difference is not necessarily biologically important.

Conversely, a gene with a large estimated fold change may remain statistically nonsignificant because of high uncertainty or limited statistical power.

The false discovery rate threshold should not be interpreted as a guarantee that exactly 5% of the reported significant genes are false discoveries.

### 9. Treatment of gene-level outliers, independent filtering and unavailable results

I retained Cook's distance-based outlier handling and independent filtering in the differential expression workflow.

Cook's distance-based procedures address potentially influential observations at the gene level.

This statistical procedure is distinct from permanently excluding complete biological samples from the dataset.

I distinguished genes with unavailable adjusted p-values from genes with available adjusted p-values that did not satisfy the significance threshold.

For the primary analysis, the number of genes tested was defined as the number of genes with available adjusted p-values.

| Comparison | Input genes | Available adjusted p-values | Unavailable adjusted p-values |
|---|---:|---:|---:|
| FSHD vs Control | 19,258 | 19,220 | 38 |
| Group 1 vs Control | 19,258 | 19,180 | 78 |
| Group 2 vs Control | 19,258 | 19,180 | 78 |
| Group 3 vs Control | 19,258 | 19,180 | 78 |
| Group 4 vs Control | 19,258 | 19,180 | 78 |

Genes with unavailable adjusted p-values were not treated as statistically nonsignificant.

The distinction was also preserved when comparing significance classifications between alternative statistical designs.

This decision improved transparency regarding the statistical availability of gene-level results.

### 10. Decision not to apply log2 fold-change shrinkage

I did not apply log2 fold-change shrinkage in the primary or sensitivity analyses.

The reported fold changes therefore correspond to the unshrunken estimates obtained from the fitted statistical models.

This approach preserved consistency across all comparisons and sensitivity assessments.

However, unshrunken fold-change estimates can be unstable for genes with low expression abundance or substantial statistical uncertainty.

Large estimated fold changes were therefore interpreted cautiously and in conjunction with adjusted p-values, expression abundance and diagnostic plots.

A future analysis could investigate whether fold-change shrinkage improves the stability and interpretability of effect-size estimates.

### 11. Preservation of the unadjusted statistical models

I retained the unadjusted differential expression analyses as a sensitivity assessment.

The primary batch-adjusted and unadjusted results were stored in separate directories:

- `results/step3_de/with_batch/`
- `results/step3_de/without_batch/`

This organization prevented one statistical design from overwriting the results of the other.

I compared the two designs using matched Ensembl gene identifiers and several quantitative reproducibility metrics.

| Metric | FSHD vs Control | Group 1 vs Control |
|---|---:|---:|
| Significant genes without batch | 6,557 | 3,150 |
| Significant genes with batch | 3,543 | 786 |
| Shared significant genes | 3,498 | 776 |
| Jaccard similarity | 0.529839 | 0.245570 |
| Significant gene retention | 53.35% | 24.63% |
| Net reduction in significant genes | 45.97% | 75.05% |
| Pearson fold-change correlation | 0.979111 | 0.960281 |
| Spearman fold-change correlation | 0.975435 | 0.965019 |

The results demonstrated substantial sensitivity of statistical significance classifications to batch adjustment.

Nevertheless, the estimated fold changes retained strong positive correlations.

I therefore considered both significant gene overlap and effect-size agreement when evaluating analytical robustness.

I did not interpret the genes losing significance after batch adjustment as automatically representing false positives.

### 12. Decision to investigate the influence of extreme PCA samples

I performed an additional sensitivity analysis in which the two extreme Group 1 PCA samples were temporarily excluded.

The reduced dataset contained 41 samples, including eight Group 1 biopsies and nine controls.

I preserved the original filtered universe of 19,258 genes and refitted the same batch-adjusted statistical model.

| Metric | Primary analysis | Reduced analysis |
|---|---:|---:|
| Total samples | 43 | 41 |
| Group 1 samples | 10 | 8 |
| Significant Group 1 genes | 786 | 19 |
| Upregulated genes | 736 | 19 |
| Downregulated genes | 50 | 0 |
| Significant selected biomarkers | 0 of 4 | 0 of 4 |

The temporary sample exclusion resulted in a net reduction of 97.58% in significant Group 1 genes.

Only 18 genes were significant in both analyses, yielding a Jaccard similarity of 0.022872.

The Pearson and Spearman correlations between estimated log2 fold changes were 0.883933 and 0.856274, respectively.

These findings demonstrated substantial sensitivity of Group 1 differential expression results to sample composition.

However, removing the samples also changed sample size, statistical power, biological composition, normalization and dispersion estimation.

The reduction in significant genes cannot therefore be attributed exclusively to technical artifacts.

I retained all 43 samples in the primary analysis and preserved the reduced results separately.

The reduced analysis was not selected as the primary analysis simply because it produced fewer significant genes.

### 13. Selection and interpretation of DUX4-associated biomarkers

I investigated four selected DUX4-associated biomarkers:

- LEUTX.
- KHDC1L.
- PRAMEF2.
- TRIM43.

These genes were retained during low-expression filtering and matched using Ensembl gene identifiers.

Their statistical significance classifications were consistent across the batch-adjusted and unadjusted models.

All 20 matched biomarker–contrast pairs retained the same significance classification and fold-change direction after batch adjustment.

None of the four biomarkers was significantly differentially expressed in Group 1, either before or after temporary exclusion of the two extreme PCA samples.

I did not interpret nonsignificant differential expression as evidence of complete absence of gene expression or DUX4-associated transcriptional activity.

Furthermore, the FSHD subgroup categories were derived from RNA-seq information associated with DUX4 target gene expression.

I therefore considered the possibility of circularity when interpreting biomarker differences across these groups.

The observed biomarker patterns were treated as a characterization of the existing subgroup classification rather than independent validation of that classification.

### 14. Selection and interpretation of diagnostic figures

I generated and examined MA plots, volcano plots and raw p-value histograms for all five differential expression comparisons under both statistical designs.

These diagnostic figures were used to examine:

- The relationship between expression abundance and estimated fold changes.
- The distribution of positive and negative expression changes.
- The relationship between estimated effect sizes and statistical evidence.
- The distribution of raw p-values.
- Potentially unusual statistical patterns.

The primary raw p-value histograms exhibited an accumulation of small p-values followed by a comparatively flatter distribution at larger p-values.

However, I did not consider these histogram patterns sufficient to establish correct model specification or complete removal of technical confounding.

The diagnostic plots were interpreted alongside the metadata assessment, statistical results and sensitivity analyses.

The figures and associated numerical results were preserved to support transparent interpretation.

### 15. Interpretation of biological findings

I examined the most statistically significant genes in the overall FSHD comparison and the Group 1 comparison.

Several highly ranked genes were associated with extracellular matrix biology, tissue remodeling, inflammation and cellular stress.

These functional associations provided plausible hypotheses concerning the biological processes contributing to the observed transcriptomic differences.

However, I did not perform formal pathway enrichment analysis or cell-type composition estimation during Step 3.

Consequently, I did not interpret the presence of individual functionally related genes as statistical evidence of pathway enrichment.

I also avoided interpreting the cross-sectional FSHD subgroup comparisons as evidence of chronological disease progression.

The observed associations do not establish causal mechanisms, direct DUX4 transcriptional regulation or clinical disease severity.

### 16. Reproducibility and preservation of analytical evidence

I organized the differential expression workflow into dedicated Python scripts for input validation, metadata assessment, model fitting, model comparison, biomarker extraction, summary generation and outlier sensitivity analysis.

The principal scripts were:

- `scripts/step3_validate_inputs.py`
- `scripts/step3_assess_batch_confounding.py`
- `scripts/step3_differential_expression.py`
- `scripts/step3_compare_models.py`
- `scripts/step3_final_summary.py`
- `scripts/step3_biomarker_analysis.py`
- `scripts/step3_outlier_sensitivity.py`

The associated numerical results, diagnostic figures and validation reports were preserved in organized subdirectories within `results/step3_de/`.

I calculated reproducibility metrics programmatically rather than relying exclusively on visual comparisons.

These metrics included Jaccard similarity, significant gene retention, net reduction in significant gene counts, Pearson correlation, Spearman correlation and agreement in expression direction.

I preserved the primary and alternative analytical results rather than replacing earlier outputs with a preferred result.

I also used progressive Git commits to document the development of the analysis and preserve the history of methodological decisions.

This approach supports traceability, transparency and computational reproducibility.

However, sensitivity analyses performed within the same dataset should not be confused with independent biological replication.

### Overall methodological limitations

Despite the validation and sensitivity assessments, several limitations remain.

| Limitation | Potential consequence |
|---|---|
| Unequal sample sizes | Differences in statistical power between comparisons |
| Incomplete overlap between batches and biological groups | Residual technical and biological confounding |
| Missing age and sex metadata for controls | Inability to adjust for demographic differences |
| Incomplete pathological and MRI metadata | Limited adjustment for clinical heterogeneity |
| Bulk RNA-seq measurements | Inability to distinguish cell-type-specific expression changes |
| Limited raw sequencing quality information | Incomplete assessment of potential technical failures |
| Expression-derived subgroup definitions | Potential circularity in biomarker interpretation |
| Unshrunken fold-change estimates | Potential instability of extreme effect-size estimates |
| Fixed low-expression filtering threshold | Possible exclusion of subgroup-specific or low-abundance genes |
| Simultaneous exclusion of two PCA samples | Inability to determine their individual contributions |
| No formal pathway enrichment analysis | Biological functional interpretations remain hypotheses |
| Cross-sectional study design | Inability to establish temporal progression or causality |
| Absence of independent cohort validation | Limited assessment of biological generalizability |

These limitations were considered when interpreting the differential expression results.

### Overall methodological conclusion

The primary differential expression analysis was performed using validated raw integer counts, a filtered universe of 19,258 genes, all 43 available samples and batch-adjusted statistical designs.

The analysis identified 3,543 significant genes in the overall FSHD-versus-Control comparison and substantial differences in the number of significant genes across the four FSHD subgroups.

Group 1 exhibited particularly strong sensitivity to both batch adjustment and temporary sample exclusion.

The number of significant Group 1 genes decreased from 3,150 in the unadjusted analysis to 786 in the primary batch-adjusted analysis and to 19 in the reduced batch-adjusted sensitivity analysis.

These observations demonstrate that statistical significance classifications can depend strongly on analytical decisions and sample composition.

Nevertheless, considerable agreement in estimated fold-change directions was retained across the alternative analyses.

My methodological approach was therefore to preserve the primary analysis, document alternative analytical choices, quantify sensitivity and explicitly acknowledge uncertainty.

The objective was not to reproduce a preferred number of significant genes or force agreement with the published study, but to perform a transparent, scientifically justified and reproducible analysis of the available dataset.

**Supporting evidence:**

- [Step 2 quality control worksheet](step2_qc.md)
- [Input validation script](../scripts/step3_validate_inputs.py)
- [Input validation report](../results/step3_de/input_validation/input_validation_report.txt)
- [Batch assessment script](../scripts/step3_assess_batch_confounding.py)
- [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt)
- [Differential expression analysis script](../scripts/step3_differential_expression.py)
- [Primary differential expression results](../results/step3_de/with_batch/)
- [Unadjusted differential expression results](../results/step3_de/without_batch/)
- [Model comparison script](../scripts/step3_compare_models.py)
- [Model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv)
- [Final summary script](../scripts/step3_final_summary.py)
- [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv)
- [Biomarker analysis script](../scripts/step3_biomarker_analysis.py)
- [Biomarker analysis report](../results/step3_de/biomarker_analysis/biomarker_analysis_report.txt)
- [Outlier sensitivity analysis script](../scripts/step3_outlier_sensitivity.py)
- [Outlier sensitivity analysis report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt)



---

## Supporting evidence and reproducibility index

This section provides a centralized index of the computational scripts, validation reports, numerical results and diagnostic figures supporting the Step 3 differential expression analysis.

The evidence is organized according to its scientific purpose to facilitate verification of the reported results and methodological decisions.

### 1. Input data and quality control

The differential expression analysis used the filtered raw integer count matrix generated during Step 2.

The selected filtering threshold retained 19,258 genes from the original 27,506 genes and preserved all 43 samples.

All four selected DUX4-associated biomarkers were retained.

Before model fitting, 27 input validation checks were performed successfully.

| Supporting evidence | Purpose |
|---|---|
| [Step 2 quality control worksheet](step2_qc.md) | Documents preprocessing, filtering, exploratory PCA and sample inclusion decisions |
| [Filtering sensitivity results](../results/step2_qc/filtering_sensitivity.csv) | Quantifies the effect of alternative filtering thresholds |
| [Biomarker retention results](../results/step2_qc/biomarker_retention.csv) | Confirms retention of the selected biomarkers |
| [Potential PCA outliers](../results/step2_qc/potential_outliers.csv) | Identifies unusual sample profiles |
| [Input validation script](../scripts/step3_validate_inputs.py) | Implements computational validation of counts and metadata |
| [Input validation report](../results/step3_de/input_validation/input_validation_report.txt) | Documents the validation results |
| [Individual input validation checks](../results/step3_de/input_validation/input_validation_checks.csv) | Provides the detailed validation outcomes |
| [Biomarker validation results](../results/step3_de/input_validation/biomarker_validation.csv) | Confirms biomarker identifiers and availability |

The locally generated input files were:

- `data/processed/counts_filtered.csv`
- `data/processed/metadata.csv`
- `data/processed/gene_names.csv`

These data files are identified by their relative paths rather than included as repository evidence links because the practical's data directory is excluded from Git tracking.

### 2. Metadata assessment and statistical design selection

The metadata assessment identified incomplete overlap between biological groups and sequencing batches.

This assessment supported the selection of batch-adjusted primary statistical models.

| Supporting evidence | Purpose |
|---|---|
| [Batch assessment script](../scripts/step3_assess_batch_confounding.py) | Implements metadata and confounding assessments |
| [Batch assessment report](../results/step3_de/batch_assessment/batch_assessment_report.txt) | Summarizes batch distribution and covariate availability |
| [Condition-by-batch distribution](../results/step3_de/batch_assessment/condition_by_batch.csv) | Documents condition representation across batches |
| [Group-by-batch distribution](../results/step3_de/batch_assessment/group_by_batch.csv) | Documents subgroup representation across batches |
| [Batch and condition overlap](../results/step3_de/batch_assessment/batch_condition_overlap.csv) | Evaluates overlap between conditions and batches |
| [Group and batch representation](../results/step3_de/batch_assessment/group_batch_representation.csv) | Evaluates subgroup representation |
| [Covariate missingness](../results/step3_de/batch_assessment/covariate_missingness.csv) | Documents missing clinical and technical metadata |
| [Batch association results](../results/step3_de/batch_assessment/batch_association.csv) | Provides descriptive association statistics |
| [Condition-by-batch figure](../results/step3_de/batch_assessment/condition_by_batch.png) | Visualizes condition distribution |
| [Group-by-batch figure](../results/step3_de/batch_assessment/group_by_batch.png) | Visualizes subgroup distribution |
| [Covariate missingness figure](../results/step3_de/batch_assessment/covariate_missingness.png) | Visualizes missing metadata |

### 3. Differential expression analysis

The differential expression models were fitted using PyDESeq2 version 0.5.4.

The primary statistical designs were:

- `~ batch + condition`
- `~ batch + group`

The corresponding unadjusted designs were preserved as sensitivity analyses.

| Supporting evidence | Purpose |
|---|---|
| [Differential expression analysis script](../scripts/step3_differential_expression.py) | Implements model fitting, contrasts and diagnostic figures |
| [Primary batch-adjusted results directory](../results/step3_de/with_batch/) | Contains the primary differential expression outputs |
| [Unadjusted results directory](../results/step3_de/without_batch/) | Contains the alternative statistical design outputs |
| [Primary model summary](../results/step3_de/with_batch/summary.txt) | Documents the primary analysis |
| [Unadjusted model summary](../results/step3_de/without_batch/summary.txt) | Documents the sensitivity analysis |
| [Primary condition design matrix](../results/step3_de/with_batch/fitted_design_condition.csv) | Records the fitted batch-adjusted condition design |
| [Primary subgroup design matrix](../results/step3_de/with_batch/fitted_design_group.csv) | Records the fitted batch-adjusted subgroup design |
| [Unadjusted condition design matrix](../results/step3_de/without_batch/fitted_design_condition.csv) | Records the fitted unadjusted condition design |
| [Unadjusted subgroup design matrix](../results/step3_de/without_batch/fitted_design_group.csv) | Records the fitted unadjusted subgroup design |

### 4. Primary differential expression results by comparison

The following files contain the complete gene-level results and corresponding significant gene subsets.

| Comparison | Complete results | Significant genes | Top 10 genes |
|---|---|---|---|
| FSHD vs Control | [Complete results](../results/step3_de/with_batch/de_FSHD_vs_Control.csv) | [Significant genes](../results/step3_de/with_batch/significant_FSHD_vs_Control.csv) | [Top 10](../results/step3_de/with_batch/top10_FSHD_vs_Control.csv) |
| Group 1 vs Control | [Complete results](../results/step3_de/with_batch/de_G1_vs_Control.csv) | [Significant genes](../results/step3_de/with_batch/significant_G1_vs_Control.csv) | [Top 10](../results/step3_de/with_batch/top10_G1_vs_Control.csv) |
| Group 2 vs Control | [Complete results](../results/step3_de/with_batch/de_G2_vs_Control.csv) | [Significant genes](../results/step3_de/with_batch/significant_G2_vs_Control.csv) | [Top 10](../results/step3_de/with_batch/top10_G2_vs_Control.csv) |
| Group 3 vs Control | [Complete results](../results/step3_de/with_batch/de_G3_vs_Control.csv) | [Significant genes](../results/step3_de/with_batch/significant_G3_vs_Control.csv) | [Top 10](../results/step3_de/with_batch/top10_G3_vs_Control.csv) |
| Group 4 vs Control | [Complete results](../results/step3_de/with_batch/de_G4_vs_Control.csv) | [Significant genes](../results/step3_de/with_batch/significant_G4_vs_Control.csv) | [Top 10](../results/step3_de/with_batch/top10_G4_vs_Control.csv) |

### 5. Primary diagnostic figures

MA plots, volcano plots and raw p-value histograms were generated for all five primary differential expression comparisons.

| Comparison | MA plot | Volcano plot | Raw p-value histogram |
|---|---|---|---|
| FSHD vs Control | [MA](../results/step3_de/with_batch/ma_FSHD_vs_Control.png) | [Volcano](../results/step3_de/with_batch/volcano_FSHD_vs_Control.png) | [Histogram](../results/step3_de/with_batch/pvalue_histogram_FSHD_vs_Control.png) |
| Group 1 vs Control | [MA](../results/step3_de/with_batch/ma_G1_vs_Control.png) | [Volcano](../results/step3_de/with_batch/volcano_G1_vs_Control.png) | [Histogram](../results/step3_de/with_batch/pvalue_histogram_G1_vs_Control.png) |
| Group 2 vs Control | [MA](../results/step3_de/with_batch/ma_G2_vs_Control.png) | [Volcano](../results/step3_de/with_batch/volcano_G2_vs_Control.png) | [Histogram](../results/step3_de/with_batch/pvalue_histogram_G2_vs_Control.png) |
| Group 3 vs Control | [MA](../results/step3_de/with_batch/ma_G3_vs_Control.png) | [Volcano](../results/step3_de/with_batch/volcano_G3_vs_Control.png) | [Histogram](../results/step3_de/with_batch/pvalue_histogram_G3_vs_Control.png) |
| Group 4 vs Control | [MA](../results/step3_de/with_batch/ma_G4_vs_Control.png) | [Volcano](../results/step3_de/with_batch/volcano_G4_vs_Control.png) | [Histogram](../results/step3_de/with_batch/pvalue_histogram_G4_vs_Control.png) |

The corresponding unadjusted diagnostic figures are preserved in the unadjusted results directory.

### 6. Sensitivity to batch adjustment

The model comparison analysis quantified the agreement between the batch-adjusted and unadjusted statistical designs.

| Supporting evidence | Purpose |
|---|---|
| [Model comparison script](../scripts/step3_compare_models.py) | Calculates gene overlap and fold-change agreement metrics |
| [Model comparison report](../results/step3_de/model_comparison/model_comparison_report.txt) | Documents the complete comparison |
| [Model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv) | Provides consolidated quantitative metrics |
| [Significant gene counts](../results/step3_de/model_comparison/significant_gene_counts.png) | Compares significant gene counts |
| [Significant gene overlap](../results/step3_de/model_comparison/significant_gene_overlap.png) | Visualizes shared and model-specific significant genes |
| [Jaccard similarity](../results/step3_de/model_comparison/jaccard_similarity.png) | Visualizes significant gene set agreement |
| [Fold-change correlations](../results/step3_de/model_comparison/fold_change_correlations.png) | Visualizes Pearson and Spearman correlations |
| [Overall FSHD fold-change comparison](../results/step3_de/model_comparison/fold_change_comparison_FSHD_vs_Control.png) | Compares overall FSHD effect estimates |
| [Group 1 fold-change comparison](../results/step3_de/model_comparison/fold_change_comparison_G1_vs_Control.png) | Compares Group 1 effect estimates |
| [Complete model comparison directory](../results/step3_de/model_comparison/) | Contains gene-level comparisons and significance transitions |

### 7. Consolidated differential expression results

The final summary analysis consolidated and validated the numerical results from both statistical designs.

| Supporting evidence | Purpose |
|---|---|
| [Final summary script](../scripts/step3_final_summary.py) | Generates consolidated numerical summaries |
| [Final summary report](../results/step3_de/final_summary/final_de_summary_report.txt) | Documents validation and consolidated results |
| [Primary differential expression summary](../results/step3_de/final_summary/primary_de_summary.csv) | Summarizes the batch-adjusted comparisons |
| [Unadjusted differential expression summary](../results/step3_de/final_summary/unadjusted_de_summary.csv) | Summarizes the alternative comparisons |
| [Combined differential expression summary](../results/step3_de/final_summary/combined_de_summary.csv) | Combines both statistical designs |
| [Worksheet differential expression table](../results/step3_de/final_summary/worksheet_de_table.csv) | Supports the required Results table |

### 8. DUX4-associated biomarker analysis

The four selected biomarkers were investigated across all five comparisons under both statistical designs.

| Supporting evidence | Purpose |
|---|---|
| [Biomarker analysis script](../scripts/step3_biomarker_analysis.py) | Extracts biomarker and top-ranked gene results |
| [Biomarker analysis report](../results/step3_de/biomarker_analysis/biomarker_analysis_report.txt) | Documents biomarker findings |
| [Primary biomarker results](../results/step3_de/biomarker_analysis/biomarkers_primary.csv) | Provides batch-adjusted biomarker statistics |
| [Unadjusted biomarker results](../results/step3_de/biomarker_analysis/biomarkers_unadjusted.csv) | Provides alternative biomarker statistics |
| [All biomarker results](../results/step3_de/biomarker_analysis/biomarkers_all_models.csv) | Contains all 40 biomarker records |
| [Biomarker model comparison](../results/step3_de/biomarker_analysis/biomarker_model_comparison.csv) | Quantifies biomarker agreement between designs |
| [Biomarker heatmap](../results/step3_de/biomarker_analysis/biomarker_log2fc_heatmap.png) | Visualizes biomarker fold changes |
| [Overall FSHD top 10 genes](../results/step3_de/biomarker_analysis/top10_FSHD_vs_Control.csv) | Supports the required top-ten gene table |
| [Primary top 10 genes across all comparisons](../results/step3_de/biomarker_analysis/top10_primary_all_comparisons.csv) | Provides subgroup-specific top-ranked genes |
| [Top 10 genes across both models](../results/step3_de/biomarker_analysis/top10_all_models.csv) | Preserves top-ranked genes from both statistical designs |

### 9. Group 1 outlier sensitivity analysis

The outlier sensitivity analysis evaluated the effect of temporarily excluding samples 32-0016 and 01-0037.

The original 43-sample analysis remained the primary analysis.

| Supporting evidence | Purpose |
|---|---|
| [Outlier sensitivity script](../scripts/step3_outlier_sensitivity.py) | Implements reduced model fitting and comparison |
| [Outlier sensitivity report](../results/step3_de/outlier_sensitivity/outlier_sensitivity_report.txt) | Documents the complete sensitivity assessment |
| [Excluded sample information](../results/step3_de/outlier_sensitivity/excluded_samples.csv) | Identifies the two temporarily excluded samples |
| [Reduced design matrix](../results/step3_de/outlier_sensitivity/reduced_design_matrix.csv) | Records the reduced fitted design |
| [Reduced differential expression results](../results/step3_de/outlier_sensitivity/de_G1_vs_Control_reduced.csv) | Provides complete reduced Group 1 results |
| [Outlier sensitivity summary](../results/step3_de/outlier_sensitivity/outlier_sensitivity_summary.csv) | Compares primary and reduced results |
| [Outlier overlap metrics](../results/step3_de/outlier_sensitivity/outlier_overlap_metrics.csv) | Provides quantitative reproducibility metrics |
| [Gene-level comparison](../results/step3_de/outlier_sensitivity/gene_comparison_G1.csv) | Compares matched gene-level results |
| [Significance transitions](../results/step3_de/outlier_sensitivity/significance_transitions.csv) | Distinguishes changes in significance and statistical availability |
| [Biomarker sensitivity comparison](../results/step3_de/outlier_sensitivity/biomarker_outlier_comparison.csv) | Evaluates biomarker robustness |
| [Reduced top 10 genes](../results/step3_de/outlier_sensitivity/top10_G1_reduced.csv) | Supports biological interpretation of the reduced analysis |
| [Significant gene count figure](../results/step3_de/outlier_sensitivity/outlier_significant_gene_counts.png) | Visualizes the reduction in significant genes |
| [Fold-change comparison figure](../results/step3_de/outlier_sensitivity/outlier_fold_change_comparison.png) | Visualizes agreement in estimated expression changes |
| [Reduced raw p-value histogram](../results/step3_de/outlier_sensitivity/outlier_reduced_pvalue_histogram.png) | Documents the reduced p-value distribution |
| [Complete outlier sensitivity directory](../results/step3_de/outlier_sensitivity/) | Preserves all associated sensitivity analysis outputs |

### 10. Key quantitative evidence for the final report

The following table summarizes selected quantitative metrics calculated programmatically during Step 3.

| Metric | Overall FSHD: batch sensitivity | Group 1: batch sensitivity | Group 1: sample sensitivity |
|---|---:|---:|---:|
| Initial significant gene count | 6,557 | 3,150 | 786 |
| Alternative significant gene count | 3,543 | 786 | 19 |
| Shared significant genes | 3,498 | 776 | 18 |
| Jaccard similarity | 0.529839 | 0.245570 | 0.022872 |
| Significant gene retention | 53.35% | 24.63% | 2.29% |
| Net reduction in significant genes | 45.97% | 75.05% | 97.58% |
| Pearson fold-change correlation | 0.979111 | 0.960281 | 0.883933 |
| Spearman fold-change correlation | 0.975435 | 0.965019 | 0.856274 |
| Direction agreement among shared significant genes | 100% | 100% | 100% |

These metrics describe complementary aspects of analytical robustness.

Jaccard similarity and significant gene retention quantify agreement between significant gene sets, while Pearson and Spearman correlations quantify agreement between estimated log2 fold changes.

Direction agreement describes the consistency of expression change directions among genes significant in both analyses.

The results demonstrate that statistical significance classifications were particularly sensitive to batch adjustment and sample composition in Group 1.

The metrics do not establish independent biological reproducibility because all comparisons were performed using the same underlying dataset or a subset of that dataset.

**Computational sources:**

- [Model comparison script](../scripts/step3_compare_models.py)
- [Model comparison summary](../results/step3_de/model_comparison/model_comparison_summary.csv)
- [Outlier sensitivity script](../scripts/step3_outlier_sensitivity.py)
- [Outlier overlap metrics](../results/step3_de/outlier_sensitivity/outlier_overlap_metrics.csv)

### 11. Traceability and open science considerations

The Step 3 workflow was organized to preserve the relationship between analytical decisions, computational scripts and generated results.

The original and alternative statistical analyses were stored separately rather than overwriting existing outputs.

Validation reports and numerical result files were retained alongside diagnostic figures.

The selected primary statistical design and sample inclusion decisions were documented together with their scientific justifications and limitations.

Progressive Git commits were used to preserve the development history of the analysis.

The locally generated input data remain subject to the practical's repository data-management instructions.

The worksheet and associated computational evidence support verification of the reported findings, provided that the required input data and software environment are available.

This approach promotes transparency, traceability and computational reproducibility while acknowledging the limitations of the available dataset.

### 12. Final Step 3 scientific summary

The differential expression analysis was performed using 19,258 filtered genes and 43 samples.

The primary batch-adjusted analysis identified the following significant gene counts:

| Comparison | Significant genes | Upregulated | Downregulated |
|---|---:|---:|---:|
| FSHD vs Control | 3,543 | 2,829 | 714 |
| Group 1 vs Control | 786 | 736 | 50 |
| Group 2 vs Control | 209 | 194 | 15 |
| Group 3 vs Control | 1,888 | 1,509 | 379 |
| Group 4 vs Control | 6,106 | 3,657 | 2,449 |

The selected DUX4-associated biomarkers exhibited heterogeneous differential expression across the FSHD subgroups.

Group 1 exhibited no statistically significant differential expression of the four selected biomarkers, despite having 786 significant genome-wide expression differences.

Sensitivity analyses demonstrated that Group 1 results were particularly sensitive to batch adjustment and the inclusion of two extreme PCA samples.

The primary analysis retained all 43 samples because sufficient evidence of technical failure was not available to justify permanent sample exclusion.

The results therefore emphasize the importance of statistical design, sample quality assessment, quantitative sensitivity analysis and transparent documentation of methodological decisions.

The findings provide a basis for the subsequent comparison with the published study in Step 4.





-
