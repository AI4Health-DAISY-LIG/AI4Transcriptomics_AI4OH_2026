# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv from Step 2. The matrix contains raw integer counts for 19,258 genes across 43 biopsies. I retained genes with at least 10 counts in at least 9 samples. Sample metadata came from data/processed/metadata.csv.
Design formula: ~ batch + condition for the overall FSHD-versus-control comparison and ~ batch + group for the four subgroup comparisons. I also ran ~ condition and ~ group to assess the effect of batch adjustm
Covariates included and why, or why not: I included sequencing batch because batches I and II contained only FSHD samples, while batches III and IV contained both FSHD and control samples. The overlap in batches III and IV supports estimation of the condition contrast after accounting for batch.
Covariates you wanted and could not include, and why: I considered age and sex, but neither was recorded in the GEO metadata for the nine controls. I also could not adjust for the specific muscle biopsied because the GEO tissue field only identifies the samples as muscle biopsies. The paper reports that the controls were all sampled from the quadriceps, while FSHD biopsies came from several muscles.
Number of samples per group: Overall: 34 FSHD and 9 controls. By RNA-seq group: G1 = 10, G2 = 5, G3 = 13 and G4 = 6, each compared with the same 9 controls.

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19,258 |3,543 |2,829 |714 |
| Group 1 vs Control |19,25 |786 |736 |50 |
| Group 2 vs Control |19,258 |209 |194 |15 |
| Group 3 vs Control |19,258 |1,888 |1,509 |379 |
| Group 4 vs Control |19,258 |6,106 |3,657 |2,449 |

The “Genes tested” column reproduces the number of rows reported by the script. In the adjusted FSHD-versus-control CSV, 19,220 of the 19,258 rows had a non-missing p-value. Rows with missing values were not counted as significant

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).
- [MA plot](../results/step3_de_batch/ma_FSHD_vs_Control.png)
- [Volcano plot](../results/step3_de_batch/volcano_FSHD_vs_Control.png)
- [P-value histogram](../results/step3_de_batch/pvalue_histogram_FSHD_vs_Control.png)

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

|Gene | log2FoldChange | padj |
|------|----------------|---------------|
|COMP | +7.6983 | 1.4876e−11 |
|CDKN1A| +3.2735| 3.0437e−09 |
|PRG4| +4.6680| 9.2623e−08|
|PLA2G2A| +5.9689 |9.2623e−08|
|TNC| +3.3529| 1.1469e−07|
|TNMD| +5.1142| 1.4849e−07|
|EPB41L3|	+1.6422 | 3.4293e−07|
|MYL4| +3.9197|	2.4585e−06|
|TNFAIP6|	+1.7521 |2.5492e−06|
|CTGF| +2.1113 |2.5492e−06|

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
The adjusted FSHD-versus-control comparison showed a strong spike near zero, with 4,675 raw p-values below 0.02. Frequencies declined across the next bins, and the upper half of the distribution had a much lower, roughly flat tail.
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
For FSHD versus controls, 3,498 genes were significant in both models at padj < 0.05. All had the same direction of effect. A further 3,062 were significant only without batch adjustment and 45 only with it. The total decreased from 6,560 to 3,543 after adjustment. All four DUX4 biomarkers remained significantly upregulated, with smaller estimated log₂ fold changes and similar standard errors.
- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.
With batch adjustment, 786 genes differed between G1 and controls at padj < 0.05, including 736 with higher and 50 with lower expression in G1. Other possible explanations include differences in the muscles biopsied, age or sex imbalance, variation in biopsy composition, and residual differences between sequencing batches. These are possible contributors that I could not separate with the available metadata.

## Decisions I made

-I used the batch-adjusted model as the main analysis because sample allocation across sequencing batches differed by condition. I kept the unadjusted results to show how much this modelling choice affected the findings.
-I kept the GEO rnaseq.rank assignments. Since the groups were defined using DUX4 target expression, higher expression of those same biomarkers in the higher-ranked groups is partly expected by design.
-I retained all 10 G1 biopsies for differential expression. Only eight had a pathology score. Their mean of 3.375 and range of 0–7 matched the paper’s reported mean of 3.4 and range of 0–7, which supports the interpretation that the count of eight refers to the pathology summary.
