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

All five raw p-value histograms showed a spike near zero, followed by a decline and a relatively flat tail at higher p-values. Among the subgroup comparisons, the spike was most pronounced in G4 vs Control and least pronounced in G2 vs Control.

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

I matched the results by Ensembl gene ID and used `padj < 0.05` for both models.

| Contrast | With batch | Without batch | Both models | With batch only | Without batch only |
|----------|-----------:|--------------:|------------:|----------------:|-------------------:|
| FSHD vs Control | 3,543 | 6,558 | 3,498 | 45 | 3,060 |
| G1 vs Control | 786 | 3,150 | 776 | 10 | 2,374 |
| G2 vs Control | 209 | 366 | 179 | 30 | 187 |
| G3 vs Control | 1,888 | 3,808 | 1,859 | 29 | 1,949 |
| G4 vs Control | 6,107 | 9,615 | 5,912 | 195 | 3,703 |

Batch adjustment reduced the number of significant genes in all five comparisons. G1 vs Control showed the largest proportional decrease, from 3,150 to 786. Of the 786 genes significant after adjustment, 776 were also significant without adjustment.

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

Despite low DUX4 biomarker expression in G1, 786 genes differed from controls in the batch adjusted model (`padj < 0.05`). Of these, 736 had higher expression and 50 had lower expression in G1. 
Possible contributors include the muscle sampled, differences in biopsy tissue composition, and age or sex differences. Age and sex were missing for all nine controls, so I could not adjust for them.
  

## Decisions I made

- I used batch adjusted models for the main results because batch was unevenly distributed across conditions.
- I ran models without batch as a sensitivity check and used `padj < 0.05` for both designs.
- I used the authors' G1–G4 assignments and kept Control as the reference group.
- I kept all 43 samples in the main analysis, including the two G1 samples that stood out in the PCA.
