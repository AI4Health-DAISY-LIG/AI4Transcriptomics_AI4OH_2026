# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv. I kept genes with at least 10 counts in 5 samples so 20455 genes and 43 samples
Design formula: We performed the analysis twice, first without batch correction and then with batch correction to see if batch had an effect on the results
Covariates included and why, or why not: I only included batch as an additional variable because samples were sequenced in different batches. I compared the results with and without this correction.
Covariates you wanted and could not include, and why: Age, sex and muscle type could also influence gene expression ( for example all controls came from quadriceps biopsies, unlike the FSHD samples), but I did not include them 
Number of samples per group: 9 controls and 34 FSHD samples (G1 = 10, G2 = 5, G3 = 13, G4 = 6).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 20455 | 3602 | 2895 | 707 |
| Group 1 vs Control | 20455 | 770 | 721 | 49 |
| Group 2 vs Control | 20455 | 207 | 192 | 15 |
| Group 3 vs Control | 20455 | 1899 | 1529 | 370 |
| Group 4 vs Control | 20455 | 6241 | 3822 | 2419 |


Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).
The results presented above are from the analysis with batch correction.



Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

I chose Group 4 vs Control with batch correction.


| Gene | Log2 fold change | Adjusted p-value |  
|------|------------------|------------------|
| CCNA1 | 8.3883 | 7.8683e-17 |
| PRAMEF6 | 10.283 | 3.6471e-16 |
| KHDC1L | 8.4863 | 4.8941e-16 |
| PRAMEF25 | 10.563 | 2.1058e-14 |
| PRAMEF26 | 10.564 | 2.1058e-14 |
| ZSCAN4 | 7.2522 | 1.3599e-13 |
| PRAMEF5 | 10.759 | 9.1009e-13 |
| MYL4 | 6.8963 | 3.2225e-12 |
| PRAMEF15 | 10.298 | 3.2225e-12 |
| SLC34A2 | 9.5964 | 1.2919e-11 |

All these genes are upregulated in group 4

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

All histograms show a peak near 0, followed by a more flat distribution. The peak is higher for group 4 and smaller for group 2. This is consistent with the number of differentially expressed genes found in each group.

- Run the analysis with and without batch in the design. Report how many genes are significant in both, and in one only.

| Comparaison | Significant in both | Only without batch | Only wuth batch |  
|-------------|---------------------|--------------------|-----------------|
| FSHD vs Control | 3553 | 3208 | 49 |
| Group 1 vs Control | 756 | 2410 | 14 |
| Group 2 vs Control | 179 | 191 | 28 |
| Group 3 vs Control | 1870 | 2008 | 29 |
| Group 4 vs Control | 6050 | 3901 | 191 |

The number of significant genes decreased in all comparisons after batch correction.

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
 think of other than the disease.

In group 1, I found 770 differentially expressed genes after batch correction, including 721 upregulated and 49 downregulated genes.

None of the four DUX4 biomarkers were significantly differentially expressed.

Other factors could explain some of these differences, such as age, sex, muscle type or differences in tissue composition. For example, all control biopsies came from the quadriceps, while FSHD biopsies came from different muscles.

## Decisions I made

I kept all 43 samples, including the two outliers found in the PCA.

I tested the analysis with and without batch correction.

I kept the results with batch correction for the main analysis because batches I and II contain no controls. Some differences in gene expression could therefore be related to batch and not only to the disease.
I did not include other covariates, but age, sex and muscle type could also influence gene expression.
