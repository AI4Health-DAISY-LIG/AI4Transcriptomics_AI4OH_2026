# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` from step 2, raw counts, genes kept with >= 10 counts in >= 9 samples (19 258 genes x 43 samples).
Design formula: `~ batch + condition` (FSHD vs Control) and `~ batch + group` (each group vs Control). `ADJUST_FOR_BATCH = True` in `scripts/step3_differential_expression.py`.
Covariates included and why, or why not: batch, because it is unbalanced across conditions (step 1: batches I and II have no control), so without it part of the FSHD vs Control difference could be a batch effect.
Covariates you wanted and could not include, and why: sex and age (missing for all 9 controls in GEO); muscle biopsied (controls all quadriceps, FSHD mostly other muscles, but not recorded per sample in GEO); family relation between controls and patients (not in GEO).
Number of samples per group: Control 9, FSHD 34 (G1 10, G2 5, G3 13, G4 6).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19 258 | 3 543 | 2 829 | 714 |
| Group 1 vs Control | 19 258 | 786 | 736 | 50 |
| Group 2 vs Control | 19 258 | 209 | 194 | 15 |
| Group 3 vs Control | 19 258 | 1 889 | 1 509 | 380 |
| Group 4 vs Control | 19 258 | 6 106 | 3 657 | 2 449 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

FSHD vs Control, `~ batch + condition` (`results/step3_de/de_FSHD_vs_Control.csv`):

| Gene | Ensembl ID | log2FC | padj |
|------|------------|--------|------|
| COMP | ENSG00000105664.10 | 7.70 | 1.5e-11 |
| CDKN1A | ENSG00000124762.13 | 3.27 | 3e-09 |
| PLA2G2A | ENSG00000188257.10 | 5.97 | 9.3e-08 |
| PRG4 | ENSG00000116690.12 | 4.67 | 9.3e-08 |
| TNC | ENSG00000041982.15 | 3.35 | 1.1e-07 |
| TNMD | ENSG00000000005.5 | 5.11 | 1.5e-07 |
| EPB41L3 | ENSG00000082397.16 | 1.64 | 3.4e-07 |
| MYL4 | ENSG00000198336.9 | 3.92 | 2.5e-06 |
| CTGF | ENSG00000118523.5 | 2.11 | 2.5e-06 |
| TNFAIP6 | ENSG00000123610.4 | 1.75 | 2.5e-06 |

All up in FSHD; mostly extracellular matrix, fibrosis and inflammation genes, which matches PC1 in step 2. None is a DUX4 biomarker.

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
  A spike near 0 and a roughly flat rest (`pvalue_histogram_FSHD_vs_Control.png`): many true differences, no sign of a badly calibrated test.
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
  Without batch (`results/step3_de/summary_no_batch.txt`, same script with `ADJUST_FOR_BATCH = False`). Overlap computed by `scripts/step3_checks.py`, saved in `results/step3_de/design_comparison.csv`:

  | Comparison | without batch | with batch | in both | without batch only | with batch only |
  |---|---|---|---|---|---|
  | FSHD vs Control | 6 559 | 3 543 | 3 498 | 3 061 | 45 |
  | Group 1 vs Control | 3 146 | 786 | 776 | 2 370 | 10 |
  | Group 2 vs Control | 366 | 209 | 179 | 187 | 30 |
  | Group 3 vs Control | 3 809 | 1 889 | 1 860 | 1 949 | 29 |
  | Group 4 vs Control | 9 615 | 6 106 | 5 912 | 3 703 | 194 |

  Adding batch almost halves the number of significant genes; nearly all genes significant with batch are also significant without it. The extra genes without batch are likely partly batch effects.
- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.
  786 genes with batch (3 146 without). The four biomarkers do not differ in group 1 (padj > 0.7). Other explanations:
  - The two outliers 01-0037 and 32-0016: fitting group 1 and the controls alone (`~ group`, no batch), 2 046 genes differ with them (10 vs 9 samples) and only 264 without them (8 vs 9) (`scripts/step3_checks.py`, `results/step3_de/outlier_check.txt`), so most of the group 1 signal comes from these two samples (extracellular matrix and inflammation genes).
  - Muscle type: controls are all quadriceps, group 1 FSHD is mostly gastrocnemius and tibialis anterior.
  - Batch, and age and sex differences that I cannot model (missing for controls).
  - Controls are relatives of patients, recruited at one site only.

## Decisions I made

- Keep `~ batch + condition` / `~ batch + group` as the main design: batch is a confounder (step 1), and the batch design gives a smaller, more conservative list that is almost a subset of the list without batch.
- Use the authors' groups (rnaseq.rank) as given. They were built from the four DUX4 biomarkers, so finding these genes up in group 4 vs Control is circular and is not independent evidence.
- Keep the two outliers in the main analysis (step 2), but report that they drive most of the group 1 vs Control result.
