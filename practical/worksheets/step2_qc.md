# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low-expression gene filtering | At least 10 raw counts in at least 9 samples | Nine corresponds to the smallest condition group. Sensitivity analysis showed that this threshold removes lowly expressed genes while retaining all four DUX4 biomarkers. A threshold of 20 counts excludes LEUTX. | 43 samples and 27,506 genes | 43 samples and 19,258 genes |

A total of 8,248 genes were removed, corresponding to 29.99% of the original genes. All 43 samples were retained.

The filtering sensitivity analysis compared minimum count thresholds of 5, 10 and 20, each requiring expression in at least 9 samples.

| Minimum counts | Minimum samples | Genes retained | Percentage retained | Biomarkers retained |
|---:|---:|---:|---:|---:|
| 5 | 9 | 21,606 | 78.55% | 4/4 |
| 10 | 9 | 19,258 | 70.01% | 4/4 |
| 20 | 9 | 17,255 | 62.73% | 3/4 |

I selected the threshold of 10 counts as a compromise between removing lowly expressed genes and preserving biologically relevant biomarkers.

Evidence:
- [Gene filtering summary](../results/step2_qc/gene_filter.txt)
- [Filtering sensitivity analysis](../results/step2_qc/filtering_sensitivity.csv)
- [Biomarker retention results](../results/step2_qc/biomarker_retention.csv)
- [Filtering sensitivity code](../scripts/step2_filtering_sensitivity.py)

Does the paper state its thresholds? Quote them if it does, say so if it does not.

Wang et al. (2019), in the Materials and Methods section under RNA-Seq analysis, state that:

> The preprocessing of RNA-Seq data started with filtering unqualified reads

The authors describe raw-read filtering, adapter trimming using Trimmomatic 0.32, alignment to the hg38 reference genome, gene annotation using GENCODE version 24, and gene counting using IntersectionStrict mode.

However, the published RNA-Seq analysis section does not explicitly report a numerical low-expression gene-filtering threshold based on a minimum number of raw counts in a minimum number of samples.

Therefore, the threshold of at least 10 raw counts in at least 9 samples is my methodological choice rather than a directly reproduced threshold from the paper. This choice is supported by my filtering sensitivity analysis and preserves all four DUX4 biomarker genes.

Source: [Wang et al. (2019), Materials and Methods — RNA-Seq analysis](https://academic.oup.com/hmg/article/28/3/476/5127144).

Evidence: [Filtering sensitivity analysis](../results/step2_qc/filtering_sensitivity.csv).

Do the four biomarker genes of the paper pass your filter? 

Yes. All four DUX4 biomarker genes reported in Wang et al. (2019) pass my selected low-expression filtering threshold of at least 10 raw counts in at least 9 samples.

The gene symbols were mapped to their corresponding Ensembl gene identifiers using GENCODE version 24.

| Biomarker gene | Ensembl gene identifier | Passes selected filter |
|---|---|---|
| LEUTX | ENSG00000213921.6 | Yes |
| KHDC1L | ENSG00000256980.4 | Yes |
| PRAMEF2 | ENSG00000120952.4 | Yes |
| TRIM43 | ENSG00000144015.4 | Yes |

The filtering sensitivity analysis showed that all four biomarkers were retained at minimum count thresholds of 5 and 10. However, increasing the threshold to 20 counts in at least 9 samples resulted in the exclusion of LEUTX, reducing biomarker retention from 100% to 75%.

These results support my selection of the intermediate threshold of 10 counts. This threshold removes 8,248 lowly expressed genes while preserving all four biologically relevant DUX4 biomarkers for downstream differential expression analysis.

Passing the expression filter does not establish that these genes are significantly differentially expressed. Their differential expression and potential biological relevance will be evaluated in the subsequent analysis.

Evidence:
- [Biomarker retention results](../results/step2_qc/biomarker_retention.csv)
- [Filtering sensitivity analysis](../results/step2_qc/filtering_sensitivity.csv)
- [Gene annotation mapping](../data/processed/gene_names.csv)
- [Reproducible filtering sensitivity code](../scripts/step2_filtering_sensitivity.py)

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition:
  - [FSHD versus control](../results/step2_qc/pca_by_condition.png)

- PCA coloured by each technical variable:
  - [Sequencing batch](../results/step2_qc/pca_by_batch.png)
  - [Instrument model](../results/step2_qc/pca_by_instrument_model.png)
  - [Tissue](../results/step2_qc/pca_by_tissue.png)

- PCA coloured by the authors' group (`rnaseq.rank`):
  - [RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)

### Additional biological and pathological variables

- [Age](../results/step2_qc/pca_by_age.png)
- [Gender](../results/step2_qc/pca_by_gender.png)
- [Pathology score](../results/step2_qc/pca_by_path_score.png)
- [Inflammation](../results/step2_qc/pca_by_inflam.png)
- [Active disease](../results/step2_qc/pca_by_active.png)
- [STIR score](../results/step2_qc/pca_by_stir.png)
- [T1 score](../results/step2_qc/pca_by_t1.png)
- [Fat fraction](../results/step2_qc/pca_by_fat_fraction.png)
- [RNA-seq score](../results/step2_qc/pca_by_rnaseq_score.png)

### PCA sensitivity analysis

To assess the robustness of the PCA results to feature selection, I compared four configurations using 500, 1,000, 2,000 and 5,000 highly variable genes.

| Number of variable genes | Condition | Sequencing batch |
|---:|---|---|
| 500 | [Figure](../results/step2_qc/pca_sensitivity/pca_500_by_condition.png) | [Figure](../results/step2_qc/pca_sensitivity/pca_500_by_batch.png) |
| 1,000 | [Figure](../results/step2_qc/pca_sensitivity/pca_1000_by_condition.png) | [Figure](../results/step2_qc/pca_sensitivity/pca_1000_by_batch.png) |
| 2,000 | [Figure](../results/step2_qc/pca_sensitivity/pca_2000_by_condition.png) | [Figure](../results/step2_qc/pca_sensitivity/pca_2000_by_batch.png) |
| 5,000 | [Figure](../results/step2_qc/pca_sensitivity/pca_5000_by_condition.png) | [Figure](../results/step2_qc/pca_sensitivity/pca_5000_by_batch.png) |

| Number of variable genes | PC1 variance (%) | PC2 variance (%) | Combined variance (%) |
|---:|---:|---:|---:|
| 500 | 58.17 | 15.56 | 73.74 |
| 1,000 | 61.80 | 13.17 | 74.97 |
| 2,000 | 63.86 | 11.17 | 75.03 |
| 5,000 | 64.67 | 9.01 | 73.68 |

The overall PCA structure remained broadly consistent across the four configurations. I selected 2,000 highly variable genes as a reasonable intermediate configuration for the main analysis. In this configuration, PC1 and PC2 together explain 75.03% of the total variance.

Reproducible analysis code:
- [Quality control and exploration](../scripts/step2_qc_exploration.py)
- [PCA sensitivity analysis](../scripts/step2_pca_sensitivity.py)

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

The PCA was performed using log2-transformed CPM expression values and the 2,000 most variable genes across all 43 samples.

PC1 explains 63.86% of the total variance, while PC2 explains 11.17%. Together, the first two principal components explain 75.03% of the variance among the selected genes.

**PC1 — Disease condition**

The main identifiable biological variable associated with PC1 is disease condition. Control samples form a relatively compact cluster towards negative PC1 values, whereas FSHD samples exhibit greater dispersion and extend towards positive PC1 values. However, several FSHD samples overlap with controls, indicating incomplete separation and substantial transcriptomic heterogeneity within the FSHD group.

**PC2 — Authors' RNA-seq group (rnaseq.rank)**

PC2 shows an association with the authors' RNA-seq classification. In particular, rank 4 samples occupy relatively high positive PC2 values, whereas lower ranks show greater overlap and dispersion. The two extreme observations, 32-0016 and 01-0037, both belong to rank 1 and have strongly negative PC2 values. Therefore, PC2 appears to capture variation associated with the authors' transcriptomic classification, although it does not perfectly separate all RNA-seq ranks.

**Assessment of technical variables**

Sequencing batch shows partial associations with the PCA structure. Batch I samples tend to occupy positive PC1 and PC2 positions, whereas batches III and IV show considerable overlap. Batch II samples are more widely dispersed. Consequently, a contribution from batch-related variation or confounding cannot be excluded.

All samples were sequenced using the Illumina HiSeq 2500 platform and were classified as muscle biopsies. Therefore, the recorded instrument model and tissue category do not vary across samples and cannot explain the observed separation.

**Overall interpretation**

Disease condition is the clearest identifiable biological variable associated with PC1, while the authors' RNA-seq rank provides an informative interpretation of PC2. Nevertheless, both components may reflect multiple biological and technical factors. These conclusions are based on visual exploration and do not establish independent or causal associations.

Evidence:
- [PCA coloured by condition](../results/step2_qc/pca_by_condition.png)
- [PCA coloured by sequencing batch](../results/step2_qc/pca_by_batch.png)
- [PCA coloured by instrument model](../results/step2_qc/pca_by_instrument_model.png)
- [PCA coloured by tissue](../results/step2_qc/pca_by_tissue.png)
- [PCA coloured by RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)
- [PCA scores for 2,000 variable genes](../results/step2_qc/pca_sensitivity/pca_scores_2000.csv)

Compare your PCA with Figure 3 of the paper. The same or not, and why:

My PCA results are qualitatively consistent with Figure 3 of Wang et al. (2019), although exact numerical reproduction has not been established.

In the published analysis, control samples cluster together, while FSHD groups 1–4 generally become progressively more distinct from controls. My PCA reproduces this overall pattern, with a relatively compact control cluster and greater transcriptomic heterogeneity among FSHD samples. The authors' RNA-seq rank is also associated with the observed PCA structure, particularly for rank 4 samples.

An important reproducibility finding is that my independent analysis identified the same two extreme FSHD samples reported in Figure 3: 01-0037 and 32-0016. Both belong to RNA-seq rank 1 and have strongly positive PC1 and negative PC2 coordinates in my analysis.

The authors reported that these two samples had low or undetectable DUX4-regulated candidate biomarker expression. Their gene set enrichment analysis identified expression changes associated with extracellular matrix, immune and inflammatory responses, and development and differentiation. These published findings suggest that their unusual transcriptomic profiles may reflect biological processes beyond DUX4 activation. However, I have not independently reproduced the enrichment analysis.

My PCA was performed using log2(CPM + 1) expression values and the 2,000 most variable genes after low-expression filtering. PC1 explains 63.86% of the variance and PC2 explains 11.17%, giving a combined explained variance of 75.03%.

Potential numerical differences between my PCA and the published analysis may arise from differences in gene filtering, feature selection, normalization, transformation or other preprocessing choices. The exact equivalence of the two computational pipelines has not been established.

Furthermore, the original authors acknowledged that differences in anatomical muscle types between FSHD and control biopsies could contribute to expression variation.

Overall, my analysis successfully reproduces the major qualitative findings of Figure 3, including the control clustering, FSHD heterogeneity, general association with RNA-seq rank and identification of both published outlier samples. Therefore, the results demonstrate qualitative reproducibility rather than confirmed exact numerical reproduction.

Source:
- [Wang et al. (2019), Figure 3 and associated Results section](https://pmc.ncbi.nlm.nih.gov/articles/PMC6337697/#F3)
- DOI: 10.1093/hmg/ddy364

Evidence:
- [PCA coloured by condition](../results/step2_qc/pca_by_condition.png)
- [PCA coloured by RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)
- [PCA scores for 2,000 variable genes](../results/step2_qc/pca_sensitivity/pca_scores_2000.csv)
- [Potential outlier investigation](../results/step2_qc/potential_outliers.csv)
- [Reproducible outlier investigation code](../scripts/step2_outlier_investigation.py)

## Samples I excluded, and why

No samples were excluded. All 43 samples (34 FSHD and 9 controls) were retained for the primary downstream analysis.

Two potential outliers, 32-0016 (GSM3186709) and 01-0037 (GSM3186676), were identified consistently across the PCA sensitivity analyses using 500, 1,000, 2,000 and 5,000 highly variable genes.

In the selected PCA configuration using 2,000 variable genes, these samples had the largest Euclidean distances from the PC1-PC2 origin.

| Sample | PC1 | PC2 | PCA distance | Batch | Library size (millions) | Detected genes |
|---|---:|---:|---:|---|---:|---:|
| 32-0016 | 133.972 | -52.683 | 143.959 | IV | 19.98 | 23,528 |
| 01-0037 | 122.777 | -65.362 | 139.092 | II | 25.86 | 22,591 |

Both samples have library sizes below the cohort's first quartile of 29.98 million counts. Nevertheless, their numbers of detected genes remain substantial, and both have more genes with at least 10 counts than the cohort median of 17,541.

The samples belong to different sequencing batches, indicating that their extreme positions are not restricted to a single batch. However, this does not exclude other technical effects or batch-related confounding.

The available clinical metadata also show differences between the two samples. Sample 32-0016 has a fat fraction of 42.8%, whereas sample 01-0037 has a fat fraction of 6.1%. Both belong to RNA-seq rank 1. Missing pathology and inflammation measurements for sample 32-0016 limit further biological interpretation.

These observations suggest that the extreme PCA positions may reflect complex biological or technical variation rather than an obvious failure of gene detection.

I decided to retain both samples because:

- PCA extremeness alone is insufficient evidence of technical failure.
- Both samples retain substantial library sizes and gene detection.
- The available quality indicators do not provide sufficient justification for exclusion.
- Genuine biological heterogeneity may contribute to their unusual expression profiles.
- Excluding samples without sufficient evidence could introduce selection bias.

This decision is provisional with respect to the available quality indicators. Raw-read quality, mapping rates, RNA integrity and contamination were not independently assessed.

An additional differential expression sensitivity analysis excluding these two samples could be performed to evaluate their influence on downstream results. This sensitivity analysis has not yet been performed.

Evidence:
- [Library size distribution](../results/step2_qc/library_sizes.png)
- [Complete sample QC summary](../results/step2_qc/sample_qc_summary.csv)
- [Potential outlier investigation](../results/step2_qc/potential_outliers.csv)
- [PCA coloured by condition](../results/step2_qc/pca_by_condition.png)
- [PCA coloured by sequencing batch](../results/step2_qc/pca_by_batch.png)
- [PCA coloured by RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)
- [Reproducible outlier investigation code](../scripts/step2_outlier_investigation.py)

## Decisions I made

### 1. Sample identification and alignment

I used the GEO metadata `title` field to match sample identifiers between the gene count matrix and the sample metadata.

The initial matching procedure based on `char:sample_id` failed to retain sample 01-0022-1. I corrected the matching procedure and introduced validation checks for unique sample identifiers and consistent sample ordering.

This correction ensured that all 43 samples were retained and correctly aligned before downstream analysis.

### 2. Low-expression gene filtering

I selected a threshold of at least 10 raw counts in at least 9 samples, corresponding to the size of the smallest condition group.

I evaluated alternative thresholds of 5, 10 and 20 counts. These retained 21,606, 19,258 and 17,255 genes, respectively.

The intermediate threshold retained 70.01% of the original 27,506 genes and preserved all four DUX4 biomarkers. The more stringent threshold of 20 counts excluded LEUTX.

Therefore, I selected the threshold of 10 counts as a reasonable compromise between removing lowly expressed genes and preserving biologically relevant information.

### 3. Gene annotation and biomarker verification

I used GENCODE version 24 to map Ensembl gene identifiers to gene symbols, consistent with the annotation version reported in the original publication.

I explicitly verified the retention of LEUTX, KHDC1L, PRAMEF2 and TRIM43 after filtering.

All four biomarkers were retained at the selected threshold, allowing their subsequent evaluation in differential expression analysis.

### 4. Normalization and transformation for PCA

I used counts per million (CPM) followed by log2(CPM + 1) transformation for exploratory PCA.

CPM normalization accounts for differences in library size, while logarithmic transformation reduces the influence of highly expressed genes and allows zero counts to be represented.

This transformation was used for exploratory analysis. Raw integer counts, rather than log-transformed CPM values, should be used for subsequent count-based differential expression analysis.

### 5. PCA feature selection and sensitivity analysis

I compared PCA configurations using 500, 1,000, 2,000 and 5,000 highly variable genes.

The combined variance explained by PC1 and PC2 was 73.74%, 74.97%, 75.03% and 73.68%, respectively.

The major sample distribution patterns remained broadly consistent across these configurations.

I selected 2,000 highly variable genes as an intermediate configuration for the main exploratory analysis. PC1 explains 63.86% and PC2 explains 11.17% of the variance among these genes.

This choice is supported by the observed stability of the PCA structure rather than solely by maximizing explained variance.

### 6. Assessment of technical and biological variation

I examined PCA plots coloured by disease condition, sequencing batch, instrument model, tissue category and the authors' RNA-seq rank.

Disease condition showed partial separation along PC1, while RNA-seq rank was associated with PC2, particularly for rank 4 samples.

Sequencing batch showed partial associations with the PCA structure. Therefore, potential batch-related variation and confounding should be considered when specifying the differential expression model.

I did not apply batch correction at this exploratory stage. Before including batch in the differential expression model, I will assess its relationship with disease condition and verify that the proposed model is identifiable.

### 7. Potential outlier investigation and sample retention

I investigated samples 32-0016 and 01-0037 because they consistently occupied extreme positions across the PCA sensitivity analyses.

I examined their library sizes, detected gene counts, sequencing batches and available clinical metadata.

Although both samples had relatively low library sizes, neither showed a marked reduction in gene detection. Their extreme PCA positions alone were insufficient evidence of technical failure.

I therefore decided to retain all 43 samples for the primary downstream analysis.

An additional differential expression sensitivity analysis excluding these two samples could help evaluate their influence on the results.

### 8. Comparison with the original publication

I compared my PCA results with Figure 3 of Wang et al. (2019).

My analysis reproduced the major qualitative patterns, including control clustering, FSHD heterogeneity, associations with the authors' RNA-seq groups and the identification of samples 32-0016 and 01-0037 as extreme observations.

I interpreted this agreement as qualitative reproducibility rather than exact numerical reproduction because identical preprocessing and computational parameters have not been established.

### Supporting evidence

- [Quality control and exploration script](../scripts/step2_qc_exploration.py)
- [Filtering sensitivity script](../scripts/step2_filtering_sensitivity.py)
- [Filtering sensitivity results](../results/step2_qc/filtering_sensitivity.csv)
- [Biomarker retention results](../results/step2_qc/biomarker_retention.csv)
- [PCA sensitivity script](../scripts/step2_pca_sensitivity.py)
- [PCA sensitivity results](../results/step2_qc/pca_sensitivity/)
- [Outlier investigation script](../scripts/step2_outlier_investigation.py)
- [Complete sample QC summary](../results/step2_qc/sample_qc_summary.csv)
- [Potential outlier results](../results/step2_qc/potential_outliers.csv)