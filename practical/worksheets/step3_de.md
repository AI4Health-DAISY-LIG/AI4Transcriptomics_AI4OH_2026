# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv; >=10 counts in >= 9 samples.
Design formula: ~ batch + condition and ~ batch + group.
Covariates included and why, or why not: Batch, because its distribution differs between FSHD and controls.
Covariates you wanted and could not include, and why: Age and sex are missing for all controls; specific biopsy sites are not recorded per sample in GEO.
Number of samples per group: Control = 9; FSHD = 34

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19258 | 3544 | 2829 | 715 |
| Group 1 vs Control | 19258 | 787 | 736 | 51 |
| Group 2 vs Control | 19258 | 209 | 194 | 15 |
| Group 3 vs Control | 19258 | 1888 | 1509 | 379 |
| Group 4 vs Control | 19258 | 6106 | 3657 | 2449 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

COMP (7.70) CDKN1A (3.27) PLA2G2A (5.97) PRG4 (4.67) TNC (3.35) TNMD (5.11) EPB41L3 (1.64) MYL4 (3.92) CTGF (2.11) TNFAIP6 (1.75)

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
 The p value histograms show a strong peak near 0

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

- FSHD vs Control: 3499 genes in both models; 3059 only without batch; 45 only with batch
- G1 vs Control: 777 genes in both models; 2373 only without batch; 10 only with batch
- G2 vs Control: 179 genes in both models; 187 only without batch; 30 only with batch
- G3 vs Control: 1859 genes in both models; 1950 only without batch; 29 only with batch
- G4 vs Control: 5912 genes in both models; 3703 only without batch; 194 only with batch

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

Group 1 has 787 significant genes compared with controls. 
It can be due to differences in sampled muscles, tissue composition, age or sex. 

## Decisions I made

- After comparing both designs, I retained batch adjustment 
- I kept all 43 samples and used padj < 0.05 to identify significant genes. 