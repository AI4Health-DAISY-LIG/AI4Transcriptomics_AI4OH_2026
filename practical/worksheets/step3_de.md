# Step 3: differential expression with PyDESeq2

## Design

Input matrix (which file, which filter): 
counts_filtered.csv - 19,258 genes - 43 samples - Step 2 rule: >= 10 counts in >= 9 samples

Design formula: 
Comparaison done with the batch adjustment (True) - batch+condition for FSHD vs Control et batch+group for G1-4 vs Control

Covariates included and why, or why not: 
Batch included to indicate if there is a potential variation - Condition (FSHD vs Control) and (G1 to G4 vs Control) to identify differentially expressed genes

Covariates you wanted and could not include, and why: X

Number of samples per group: Control = 9 - G1 = 10 - G2 = 5 - G3 = 13 - G4 = 6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control    | 19,258 | 3,543 | 2,829 | 714  |
| Group 1 vs Control | 19,258	|  786  |  736  |  50  |
| Group 2 vs Control | 19,258	|  209  |  194  |  15  |
| Group 3 vs Control | 19,258	| 1,888 | 1,509 | 379  |
| Group 4 vs Control | 19,258	| 6,106 | 3,657 | 2,449|

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

(AI use --> I used python code to get the top 10 genes based on adjusted p-values and the overlap analysis)

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change: All 10 genes show positive log2 fold changes, which shows higher expression in FSHD samples than with Controls

COMP	+7.6983 
CDKN1A	+3.2735
PRG4	+4.6680
PLA2G2A	+5.9689
TNC	+3.3529
TNMD	+5.1142
EPB41L3	+1.6422
MYL4	+3.9197
CTGF	+2.1113
TNFAIP6	+1.7521

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
The p-value histogram shows a strong peak near 0, followed by a rapid decrease in frequency as p-values increase. This indicates a large number of genes with small p-values.
We can suggest that it represent a differential expression between FSHD and Control samples.

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
Significant in both analyses	3,498 - Only with batch adjustment	45 - Only without batch adjustment	3,059

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease. 
  G1 shows 786 significantly differentially expressed genes compared with the controls after batch adjustment. 
  Other factors could explain these differences, such as muscle tissue composition or inter-individual variability. However, the comparison between the models with and without batch adjustment supports the idea that batch effects may explain a large part of the observed differences. 
  The number of significant genes decreases from 3,150 to 786 after batch adjustment.

## Decisions I made

- I decided to include batch as a technical covariate in the differential expression models to account for potential batch-related variation. 
The number of significant genes decreased after batch adjustment in all comparisons. This suggests that batch effects may influence the results. The partial association between batch and condition will be considered when we are going to interpret the results.
- TODO 2 = Because the groups were defined using the expression of DUX4 target genes, testing these same genes between each group and the controls introduces a selection bias. These genes are more likely to appear differentially expressed because their expression was already used to define the groups.
- The comparison between the models with and without batch adjustment showed a substantial decrease in the number of significant genes in G1 (from 3,150 to 786). It make me think that batch effects may explain a large part of the observed differences.