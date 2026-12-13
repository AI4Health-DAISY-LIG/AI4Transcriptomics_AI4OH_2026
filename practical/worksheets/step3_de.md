# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter):

data/processed/counts_filtered.csv, generated in Step 2 from the raw gene-count matrix. The matrix contains 19,258 genes and 43 samples. The Step 2 filter retained genes with at least 10 counts in at least 9 samples. These are filtered raw counts (not FPKM or normalized counts), as required by PyDESeq2.

Design formula: The primary model includes batch:
- FSHD vs Control: ~ batch + condition
- Each author-defined group vs Control: ~ batch + group
A sensitivity analysis was also run without batch:
- FSHD vs Control: ~ condition
- Each author-defined group vs Control: ~ group

Covariates included and why, or why not: 

batch was included in the primary model as a technical covariate because the Step 1 audit and Step 2 PCA indicated that batch could contribute to variation between samples. The condition model compares FSHD with Control; the group model compares each author-defined FSHD group with Control.

Covariates you wanted and could not include, and why: 

Age and gender were considered, but values are available for only 34 of the 43 samples. Several pathology-related variables are also incomplete. They were not added to these models because missing values would reduce the number of samples and the group sizes are already small, especially for G2 (5) and G4 (6). The available tissue annotation was the same for all samples ("muscle biopsy"), so it could not be used as a covariate. However, the GEO metadata does not provide a sufficiently detailed and complete muscle-site variable for reliable adjustment across all samples.

 Therefore, potential differences in the specific muscle sampled remain a limitation.  rnaseq.rank was used to define the four groups rather than being added as a separate covariate.

There is also an important limitation to batch adjustment: batches I and II contain no Control samples. Batch and condition are therefore not fully crossed, so the batch-adjusted results should be interpreted with this limitation in mind.

Number of samples per group:
- Condition analysis: Control = 9; FSHD = 34.
- Author-defined group analysis: Control = 9; G1 = 10; G2 = 5; G3 = 13; G4 = 6.
- Total: 43 samples.

## Results

| Comparison         | Genes tested | padj < 0.05 | of which up | of which down |
|--------------------|--------------|-------------|-------------|---------------|
| FSHD vs Control    |19,258        |3,543        |2,829        |714            |
| Group 1 vs Control | 19,258       |787          |736          | 51            |
| Group 2 vs Control |19,258        | 209         | 194         |15             |
| Group 3 vs Control |19,258        | 1890        | 1509        | 381           |
| Group 4 vs Control |19,258        | 6107        | 3657        | 2450          |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

The script generated an MA plot, volcano plot and p-value histogram for each comparison. The batch-adjusted figures are in results/step3_de/ after the second run. 
The two sets of results were saved separately:
- Batch-adjusted results: results/step3_de/
- Results without batch adjustment: results/step3_de_without_batch/

The script was run with ADJUST_FOR_BATCH = True for the primary analysis. It was then run with ADJUST_FOR_BATCH = False for the sensitivity analysis, and the first set of outputs was preserved separately.
For each comparison, the filenames follow the pattern ma_<comparison>.png, volcano_<comparison>.png and pvalue_histogram_<comparison>.png.

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

Gene	               log2 fold change            	Adjusted p-value
COMP	                   7.6983	                     1.4876e-11
CDKN1A	                  3.2735	                   3.0437e-09
PLA2G2A	                  5.9689	                   9.2623e-08
PRG4	                    4.6680	                    9.2623e-08
TNC	                       3.3529                   	1.1469e-07
TNMD	                    5.1142	                    1.4849e-07
EPB41L3	                  1.6422	                    3.4293e-07
MYL4	                    3.9197	                    2.4585e-06
TNFAIP6	                  1.7521	                     2.5492e-06
CTGF	                    2.1113	                      2.5492e-06

All ten genes have positive log2 fold changes, meaning their estimated expression is higher in FSHD than in Control in this contrast.

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

For the FSHD vs Control batch-adjusted comparison, the histogram has a pronounced spike near zero and a broad, relatively low distribution across the rest of the p-value range. This is consistent with a mixture of genes showing evidence of differential expression and genes without strong evidence of a difference. The histograms should be considered separately for each comparison because their shapes and signal strengths can differ.


- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

  Significance is defined as padj < 0.05. The table compares the significant-gene sets from the two models.

  Comparison	     Significant in both	    Only without batch	   Only with batch
  -----------------------------------------------------------------------------------------
FSHD vs Control       	3,498                	3,059	                    45
Group 1 vs Control	      777	                2,373	                    10
Group 2 vs Control	      179	                 187	                    30
Group 3 vs Control	     1,861	               1,948	                  29
Group 4 vs Control	     5,912	               3,703	                 195

Including batch reduced the total number of significant genes in every comparison, although some genes were significant only in the batch-adjusted model. This indicates that the results are sensitive to the design formula. Because batches I and II have no Control samples, batch adjustment is not a perfect separation of technical and condition effects; this limitation should be considered when interpreting the differences.


- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

  In the batch-adjusted Group 1 vs Control comparison, 787 genes have padj < 0.05 (736 up and 51 down). Without batch adjustment, 3,150 genes are significant.

The four paper biomarkers are not significantly different in the batch-adjusted Group 1 vs Control result:

Biomarker	   Adjusted p-value
LEUTX	         0.83935
KHDC1L	       0.92929 
PRAMEF2	       0.87171
TRIM43	       0.74266

Possible explanations for differences between Group 1 and Controls, other than the disease effect itself, include:
 Technical batch effects or other library/preparation differences.
 Differences in sample composition, such as the proportions of muscle, fat and connective tissue.
 Variation in inflammation or disease activity between biopsies.
 Differences in age or gender.
 Variation in biopsy location, sample quality or RNA quality.
 The author-defined groups were created using DUX4 target-gene expression, so comparisons involving these groups are not fully independent of the expression patterns used to define them.
These are possible explanations, not conclusions established by this differential-expression analysis.

## Decisions I made

1-I used data/processed/counts_filtered.csv, containing filtered raw counts from Step 2, rather than FPKM or normalized counts.
2-I retained the Step 2 filter: at least 10 counts in at least 9 samples. This left 19,258 genes and all 43 samples.
3-I used Control as the reference level for all contrasts.
4-I used ~ batch + condition and ~ batch + group as the primary designs because batch may contribute technical variation. I also ran ~ condition and ~ group without batch as sensitivity analyses.
5-I did not add age, gender or pathology variables because several are missing for 9 or more samples, and adding multiple covariates would further reduce the available sample size. 
The GEO metadata records all samples as "muscle biopsy", but it does not provide sufficiently detailed and complete muscle-type information for reliable adjustment across all samples. Therefore, specific muscle-type differences could not be included as a covariate and remain a limitation.

7-I selected FSHD vs Control in the batch-adjusted model for the top-10-gene table and reported genes in order of adjusted p-value.
8-I interpreted the batch-adjusted results cautiously because batches I and II have no Control samples, meaning batch and condition are not fully crossed.
9-I noted that the author-defined groups are based on DUX4 target-gene expression. Therefore, differential-expression results for these groups, especially DUX4 target genes, should be interpreted with care because the grouping is related to the expression signal being studied.

