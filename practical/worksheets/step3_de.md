# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` (step 2): 19258 genes x 43 samples.
Design formula: `~ condition` and `~ group` (design 1). I also ran `~ batch + condition` and `~ batch + group` (design 2, in `results/step3_de_batch/`). The table below is design 1.
Covariates included and why, or why not: batch only in design 2, because batches I and II have no controls.
Covariates you wanted and could not include, and why: age and sex, they are missing for the controls.
Number of samples per group: Control 9, FSHD 34 (Group 1: 10, Group 2: 5, Group 3: 13, Group 4: 6).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19258 | 6557 | 4656 | 1901 |
| Group 1 vs Control | 19258 | 3146 | 2772 | 374 |
| Group 2 vs Control | 19258 | 366 | 330 | 36 |
| Group 3 vs Control | 19258 | 3808 | 2929 | 879 |
| Group 4 vs Control | 19258 | 9615 | 5231 | 4384 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

FSHD vs Control (design 1):

| Gene | log2 fold change | padj |
|------|------------------|------|
| COMP | 7.04 | 1.9e-12 |
| PLA2G2A | 7.04 | 4.1e-11 |
| CDKN1A | 3.65 | 1.4e-10 |
| PRG4 | 5.27 | 2.2e-10 |
| MYL4 | 5.05 | 1.7e-09 |
| TNMD | 5.28 | 1.7e-09 |
| EPB41L3 | 1.90 | 1.7e-09 |
| SPP1 | 6.32 | 2.1e-09 |
| TNC | 3.78 | 2.1e-09 |
| ADAM12 | 5.37 | 3.1e-09 |

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
  - A very big spike near 0 (45% of the genes have p < 0.05 in FSHD vs Control), then it goes down slowly and is flat after p = 0.6. Many genes are different.
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
  - FSHD vs Control: 6557 without batch, 3543 with batch. In both: 3498. Only without batch: 3059. Only with batch: 45.
  - Group 1 vs Control: 3146 without batch, 786 with batch. In both: 776.
- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.
  - 3146 genes (786 with batch).
  - Batch: the controls are only in batches III and IV.
  - The controls are all quadriceps from family members, the FSHD biopsies come from different muscles.
  - Different cell types in the biopsies.
  - Two outlier samples (01-0037 and 32-0016).
  - The groups were made with the DUX4 target genes, so testing them is circular.

## Decisions I made

- Used the filtered matrix from step 2 and the authors' groups as they are.
- Ran both designs to compare them.
- Design I keep, and why: with batch, because the controls are only in batches III and IV. The tables above are without batch, to compare with the paper.
