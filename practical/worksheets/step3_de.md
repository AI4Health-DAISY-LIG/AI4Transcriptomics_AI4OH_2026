# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): 
Design formula: 
Covariates included and why, or why not: 
Covariates you wanted and could not include, and why: 
Number of samples per group: 

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19258 | 3543 | 2829 | 714 |
| Group 1 vs Control | 19258 | 786 | 736 | 50 |
| Group 2 vs Control | 19258 | 209 | 194 | 15 |
| Group 3 vs Control | 19258 | 1888 | 1509 | 379 |
| Group 4 vs Control | 19258 | 6106 | 3657 | 2449 |


Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2 fold change:

FSHD vs Control 

| Gene name | log2 Fold Change | padj  |
|------------|--------------|-------------|
|     COMP   |       7.6983 |  1.487600e-11 |
|   CDKN1A   |       3.2735 |  3.043700e-09 |
|  PLA2G2A   |       5.9689 |  9.262300e-08 |
|     PRG4   |       4.6680 |  9.262300e-08 |
|      TNC   |       3.3529 |  1.146900e-07 |
|     TNMD   |       5.1142 |  1.484900e-07 |
|  EPB41L3   |       1.6422 |  3.429300e-07 |
|     MYL4   |       3.9197 |  2.458500e-06 |
|  TNFAIP6   |       1.7521 |  2.549200e-06 |
|     CTGF   |       2.1113 |  2.549200e-06 |


## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
It is a flat part witg a spike near 0. 



- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

| Comparison	| without batch	| with batch |
|------------|--------------|-------------|
| FSHD vs Control |	6557	| 3543 | 
| Group 1 vs Control |	3146 |	786 |
| Group 2 vs Control	| 366	| 209 |
| Group 3 vs Control |	3808	| 1888 |
| Group 4 vs Control	| 9615 |	6106 |	

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

There is 786 significant genes in group1 vs control. Possible explanation are : 
- Batch: group 1 biopsies are spread over several batches while the controls are only in III and IV; adjusting for batch only partly removes this.
- Age and sex: unknown for the controls, so any difference is not adjusted.
- Muscle sampled: controls are quadriceps; if the FSHD biopsies come from other muscles, muscle-specific genes differ without any disease.
- Tissue composition (fat, fibrosis, inflammation, regenerating fibres) differs between biopsies and is not part of the design.
- Library size and sequencing depth vary from about 17 to 80 million counts and are only handled by size factors.



## Decisions I made

-
Kept ~ batch + factor and report the comparison with ~ factor, because batch is unbalanced between conditions (above) and the PCA does not show batch clusters in the main body of the data but does show overlap between batch I and group 4.