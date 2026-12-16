# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv => there are 19 258 genes and 43 samples after filtering. The kept genes are those who were filtered by: min.10 counts in at least 9 samples. 
Design formula: 
FSHD vs control: ~batch+condition
Group comparisons: ~batch +group
both were tested with and without batch adjustment
Covariates included and why, or why not: Batch for technicl variation between sequencing batches (can influence and be different). Condition or group is biological varible - the main question of the study, hence must be considered.
Covariates you wanted and could not include, and why: as it was mentioned in step 1, the age and sex missed some values for controls, hence were not included, but could be as biological variables as the expression of genes can be changes with the age or be different between female and male.
Number of samples per group: 
Condition: control = 9, FSHD = 34
Group: control = 9, G1 = 10, G2 = 5, G3 = 13, G4 = 6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19258 | 3543|2829 |714 |
| Group 1 vs Control | 19258| 787|736|51 |
| Group 2 vs Control | 19258| 209|194 |15 |
| Group 3 vs Control | 19258|1890 |1509|381 |
| Group 4 vs Control | 19258| 6107|3657 | 2450|

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

gene_name,log2FoldChange,padj
ENSG00000105664.10,COMP,7.6983,1.4876e-11
ENSG00000124762.13,CDKN1A,3.2735,3.0437e-09
ENSG00000188257.10,PLA2G2A,5.9689,9.2623e-08
ENSG00000116690.12,PRG4,4.668,9.2623e-08
ENSG00000041982.15,TNC,3.3529,1.1469e-07
ENSG00000000005.5,TNMD,5.1142,1.4849e-07
ENSG00000082397.16,EPB41L3,1.6422,3.4293e-07
ENSG00000198336.9,MYL4,3.9197,2.4585e-06
ENSG00000123610.4,TNFAIP6,1.7521,2.5492e-06
ENSG00000118523.5,CTGF,2.1113,2.5492e-06


## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
Based on the obtained figure, there is a high sharp pick, spike, near the 0.0, and after this value there is a sharp decrease of distribution for values from 0.0 till 1.0. This leads to the conclusion that there is a different expression between FSHD and control, while other genes have larger p values and ot sigificant differences.
- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
  comparison,significant_in_both,only_without_batch,only_with_batch
FSHD_vs_Control,3498,3059,45
G1_vs_Control,777,2369,10
G2_vs_Control,179,187,30
G3_vs_Control,1861,1948,29
G4_vs_Control,5912,3703,195

Batch adjustment changed the number of significant genes (especially for FSHD vs Control and G1 vs Control). This leads to teh thought that technical batch effects may influence the results. The batch-adjusted model was used for the main results.

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.
From [G1_vs_Control] of thr ~batch+group , the amount of genes that differ = 787 (padj<0.05), including 736 upregulated and 51 downregulated genes.
Probably, other than disease, might be the limited sample size or maybe the nature of biopsy.
## Decisions I made
- Filter was applied: 19 258 genes were kept across 43 samples.
- The batch was included in the design to consider for potential technical variation.
- Two models with and without batch adjustment were compared to assess the influence of batch on differential expression results. And, as a result, the batch-adjusted model for the main results was used.
- I did not include age and sex as covariates as the values were missing for the control samples.
- I interpreted differential expression as an association with the groups.
