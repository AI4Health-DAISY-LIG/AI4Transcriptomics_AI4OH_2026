# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` from Step 2. I kept genes with at least 10 raw counts in at least 9 samples. The matrix contained 19,258 genes and 43 samples.

Design formula: `~ batch + condition` for FSHD vs Control and `~ batch + group` for the four group comparisons. I also ran `~ condition` and `~ group` to check how the results changed without batch.

Covariates included and why, or why not: I included batch because the controls were all in batches III and IV, while the FSHD samples were spread across all four batches.

Covariates you wanted and could not include, and why: Age and sex were missing for all 9 controls. The GEO tissue field said `muscle biopsy` for every sample and did not identify the specific muscle for each biopsy.

Number of samples per group: Control = 9 and FSHD = 34. Within FSHD, G1 = 10, G2 = 5, G3 = 13 and G4 = 6.

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 3,543 | 2,829 | 714 |
| Group 1 vs Control | 19,258 | 786 | 736 | 50 |
| Group 2 vs Control | 19,258 | 209 | 194 | 15 |
| Group 3 vs Control | 19,258 | 1,888 | 1,509 | 379 |
| Group 4 vs Control | 19,258 | 6,107 | 3,657 | 2,450 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

Top 10 genes by adjusted p-value for FSHD vs Control (`~ batch + condition`):

| Gene | log2 fold change | Adjusted p-value |
|------|------------------|------------------|
| COMP | 7.6983 | 1.4876e-11 |
| CDKN1A | 3.2735 | 3.0437e-09 |
| PLA2G2A | 5.9689 | 9.2623e-08 |
| PRG4 | 4.6680 | 9.2623e-08 |
| TNC | 3.3529 | 1.1469e-07 |
| TNMD | 5.1142 | 1.4849e-07 |
| EPB41L3 | 1.6422 | 3.4293e-07 |
| MYL4 | 3.9197 | 2.4585e-06 |
| CTGF | 2.1113 | 2.5492e-06 |
| TNFAIP6 | 1.7521 | 2.5492e-06 |

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

## Decisions I made

-
