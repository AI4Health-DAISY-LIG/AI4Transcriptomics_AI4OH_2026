# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design
Input matrix (which file, which filter): Design formula: Covariates included and why, or why not: Covariates you wanted and could not include, and why: Number of samples per group:

**Input matrix** (which file, which filter): `counts_filtered.csv` from step 2 (raw counts, 20,455 genes, 43 samples).

**Design formula:** `batch + condition` (FSHD vs Control) and `batch + group`(each group vs Control).

**Covariates included and why, or why not**: batch, because batches I and II contain only FSHD biopsies. Without it, the model can't tell a batch difference from a disease effect.

**Covariates you wanted and could not include, and why**: age, sex, muscle and site. GEO doesn't give them for the controls.

**Number of samples per group**: Control 9, FSHD 34 (group 1: 10, group 2: 5, group 3: 13, group 4: 6).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 20,455 | 3,602 | 2,895 | 707 |
| Group 1 vs Control | 20,455 | 771 | 723 | 48 |
| Group 2 vs Control | 20,455 | 207 | 192 | 15 |
| Group 3 vs Control | 20,455 | 1,899 | 1,528 | 371 |
| Group 4 vs Control | 20,455 | 6,240 | 3,822 | 2,418 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

**Group 4 vs Control:**

CCNA1 (8.4), PRAMEF6 (10.3), KHDC1L (8.5), PRAMEF25 (10.6), PRAMEF26 (10.6),
ZSCAN4 (7.3), PRAMEF5 (10.8), PRAMEF15 (10.3), MYL4 (6.9), SLC34A2 (9.6).

Most of them are known DUX4 targets, and KHDC1L is one of the paper's four biomarkers. So group 4 shows the strongest DUX4 signal, as in the paper.

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

  About the p-vaue on the histogram we can see a big spike near 0 and a flat part on the right. That's the expected shape: many genes really differ between FSHD and controls.

- Run the analysis with and without batch in the design. Report how many genes are significant in both, and in one only.

  For FSHD vs Control: 3,553 genes in both, 3,208 only without batch, 49 only with batch. Adding batch removes at least half of the genes, but almost every gene found with batch is also found without it.
The other comparisons show the same pattern.

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes that differ between group 1 and the controls, and list the explanations you can think of other than the disease.

  771 genes, but none of the four biomarkers. Other possible explanations:

  - the controls come from a different muscle (quadriceps);
  - the controls are different (age, gender);
  - the two sites used different needles;
  - the two outliers (01-0037 and 32-0016) are in group 1, but they don't explain everything: without them, group 1 still differs from the controls.

## Decisions I made

- **Design**: I keep batch, because batches I and II have only FSHD biopsies. The biomarkers stay significant.
- **Threshold**: padj < 0.05, since the paper doesn't give one.
- **Samples**: I keep all 43 samples..
- **Groups**: the authors built them from DUX4 target genes, so these genes are high in group 4 partly by definition.
