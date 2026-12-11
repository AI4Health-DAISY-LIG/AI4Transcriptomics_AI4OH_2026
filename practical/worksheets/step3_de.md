# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): I used data/processed/counts_filtered.csv. After filtering, 19,258 genes remained across 43 samples. The filtering threshold was at least 10 counts in at least 9 samples.

Design formula: I used batch + condition to compare FSHD with controls and batch + group to compare each FSHD group with controls. I also ran the analysis without batch to see how it affected the results.

Covariates included and why, or why not: I included batch because it is a technical factor that can affect gene expression. The samples were not equally distributed between batches, so I wanted to check whether adjusting for batch would change the results.
Batch distribution was not balanced across conditions. Batches I and II contained only FSHD samples, while batches III and IV contained both FSHD and Control samples. This association between batch and condition means that batch adjustment should be interpreted cautiously. However, the overlap in batches III and IV allows some estimation of the condition effect.

Covariates you wanted and could not include, and why: I considered age and gender, but these information were missing for some samples, especially the Controls. I therefore did not include them.
Number of samples per group:
Control = 9 
FSHD = 34
G1 = 10
G2 = 5
G3 = 13
G4 = 6 

## Results

Results from analysis with batch adjustment:

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19 258 |3 543 |2 829 |714 |
| Group 1 vs Control |19 258 |787 |736 |51 |
| Group 2 vs Control |19 258 |209 |194 |15 |
| Group 3 vs Control |19 258 |1 890|1 509 |381 |
| Group 4 vs Control |19 258 |6 107 |3 657 |2 450 |


Results without batch adjustment

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19 258 |6 557 |4 656 |1 901 |
| Group 1 vs Control |19 258 |3 146 |2 772 |374 |
| Group 2 vs Control |19 258 |366 |330 |36 |
| Group 3 vs Control |19 258 |3 809|2 929 |880 |
| Group 4 vs Control |19 258 |9 615 |5 231 |4 384 |

Figures: MA plots, volcano plots and p-value histograms are saved separately:
- results/step3_de_with_batch/ (with batch adjustment)
- results/step3_de_no_batch/ (without batch adjustment)

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

FSHD vs Control comparison with batch adjustment. The table shows the 10 genes with the lowest adjusted p-values and their log2 fold changes.

| Rank | Genes | Adjusted p-value | log2 fold change|
|------------|--------------|-------------|-------------|
|1|COMP|1.4876e-11|7.6983|
|2|CDKN1A|3.0437e-09|3.2735|
|3|PRG4|9.2623e-08|4.6680 |
|4|PLA2G2A|9.2623e-08|5.9689|
|5|TNC|1.1469e-07|3.3529|
|6|TNMD|1.4849e-07|5.1142|
|7|EPB41L3|3.4293e-07|1.6422|
|8|MYL4|2.4583e-06|3.9197|
|9|CTGF|2.5492e-06|2.1113|
|10|TNFAIP6|2.5492e-06|1.7521|

All 10 genes have positive log2 fold changes meaning they have higher expression in FSHD than in controls.

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

The histograms show a clear spike near 0, followed by a decrease in the number of genes as the p-value increases. The distribution is not completely flat. This pattern is seen in both analyses, with and without batch adjustment. It suggests that many genes have low p-values and may be differentially expressed.

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

I compared the results from the analyses with and without batch adjustment

| Comparison | in both | With batch | Without batch |
|------------|--------------|-------------|
| FSHD vs Control |3 498|45 |3 059 |
| Group 1 vs Control |777 |10 |2 369 |
| Group 2 vs Control |179 |30 |187 |
| Group 3 vs Control |1 861 |29 |1 948|
| Group 4 vs Control |5 912 |195 |3 703|

Most genes identified in the batch-adjusted analysis were also significant without batch adjustment. However, the analysis without batch adjustment identified many additional significant genes, especially for FSHD vs Control and G4 vs Control. This shows that including batch in the design has a clear effect on the results

- ### Group 1 biopsies

For G1 compared with the controls, I found 787 significant genes with batch adjustment and 3,146 without batch adjustment.

Apart from the disease itself, differences between the biopsies could explain the low expression of the biomarkers. For example, the proportion of muscle cells and other cell types may vary between samples. The biopsies may also come from different muscles. Individual differences and technical factors, including batch effects, could also influence gene expression.

An additional limitation is that the FSHD groups were defined using the expression of DUX4-related biomarkers. Therefore, comparing these groups for the same biomarkers involves a degree of circularity, because their expression contributed to the group classification in the first place.


For G1 compared with the Controls, I found 787 significant genes with batch adjustment and 3,146 without batch adjustment.

Apart from the disease itself, differences between the biopsies could explain the low expression of the biomarkers. For example, the proportion of muscle cells and other cell types may vary between samples. The biopsies may also come from different muscles. Individual differences and technical factors, including batch effects, could also influence gene expression.

## Decisions I made

-Used the filtered count matrix with 19,258 genes and 43 samples.
-Ran the analysis with and without batch adjustment to compare the results.
-Used an adjusted p-value threshold of 0.05 to identify significant genes.
-Kept the batch-adjusted analysis as the main analysis for interpretation.
-Compared the number of significant genes between the two analyses.
-Took the effect of batch into account when interpreting the results.
