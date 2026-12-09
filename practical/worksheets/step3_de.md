# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv metadata.csv; filter: min_count = 12, n_top=500
Design formula: ~ batch + condition and ~ batch + group
Covariates included and why, or why not:

 I included batch in the adjusted model. G1 was especially affected by model selection, with the number of significant genes reduced by about 75%, significant genes from other groups also reduced. The controls only appear in batch III and IV, while FSHD appears in all four batches. When directly comparing the two groups, differences in expression specific to batch I and II may also be considered disease differences. By  placing the batch into the model, FSHDs and controls within the same batch in III and IV can be used to distinguish batch differences and disease differences.

Covariates you wanted and could not include, and why: Age and sex were unavailable for the controls. age and sex may contribute partially to the patients' conditions.
Number of samples per group: Control=9, G1=10, G2=5, G3=13, G4=6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 18726   | 3528        | 2805        | 723           |
| Group 1 vs Control | 18726| 790         | 739         | 51            |
| Group 2 vs Control | 18726| 212         | 197         | 15            |
| Group 3 vs Control | 18726| 1889        | 1503        | 386           |
| Group 4 vs Control | 18726| 6077        | 3621        | 2456          |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

| gene_name | log2FoldChange | padj         |
|-----------|----------------|--------------|
| COMP      | 7.698353       | 1.447640e-11 |
| CDKN1A    | 3.273516       | 2.970637e-09 |
| PRG4      | 4.668068       | 8.996241e-08 |
| PLA2G2A   | 5.968936       | 8.996241e-08 |
| TNC       | 3.352817       | 1.118463e-07 |
| TNMD      | 5.114179       | 1.443776e-07 |
| EPB41L3   | 1.642275       | 3.283614e-07 |
| MYL4      | 3.919649       | 2.397395e-06 |
| TNFAIP6   | 1.752074       | 2.465897e-06 |
| CTGF      | 2.111314       | 2.465897e-06 |

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
Yes, there's a spike near 0, then the curve descends gradually until it becomes almost flat.

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

common in both models: 3485
only significant in model with batch: 43
only significant in model without batch: 3011

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

[G1_vs_Control] genes tested: 18726  padj < 0.05: 790  up: 739  down: 51
In the batch-adjusted model, 790 genes differed significantly between Group 1 and controls, and 739 upregulated, 51 downregulated, when adjusted p-value < 0.05.

Differences in the muscles sampled, age, sex might account for the differences. Different muscles may have different expression patterns; Age and sex information are missing, thus they can't be included in the model.

## Decisions I made

I used ~ batch + group for the group comparisons and ~ batch + condition for the pooled comparison
