# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv. I kept genes with at least 10 counts in 9 samples so 19258 genes and 43 samples
Design formula: We performed the analysis twice, first without batch correction and then with batch correction to see if batch had an effect on the results
Covariates included and why, or why not: I only included batch as an additional variable because samples were sequenced in different batches. I compared the results with and without this correction.
Covariates you wanted and could not include, and why: Age, sex and muscle type could also influence gene expression ( for example all controls came from quadriceps biopsies, unlike the FSHD samples), but I did not include them 
Number of samples per group: 9 controls and 34 FSHD samples (G1 = 10, G2 = 5, G3 = 13, G4 = 6).

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19258 |3543 |2829 |714 |
| Group 1 vs Control |19258 |786 | 736|50 |
| Group 2 vs Control | 19258|209 | 194|15 |
| Group 3 vs Control | 19258|1889 |1509 |380 |
| Group 4 vs Control |19258 |6106 |3657 |2449 |


Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).
The results presented above are from the analysis with batch correction.



Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

I chose Group 4 vs Control with batch correction.


| Gene | Log2 fold change | Adjusted p-value |  
|------|------------------|------------------|
|CCNA1|8.3|8.8e-17|
|PRAMEF6|10.2|3.7e-16|
|KHDC1L|8.4|4.9e-16|
|PRAMEF25|10.5|2.1e-14|
|PRAMEF26|10.5|2.1e-14|
|ZSCAN4|7.25|1.4e-13|
|PRAMEF5|10.7|9.03e-13|
|PRAMEF15|10.298|3.2e-12|
|MYL4|6.896|3.23e-12|
|PRAMEF9|10.3|1.3e-11|

All these genes are upregulated in group 4

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

All histograms show a peak near 0, followed by a more flat distribution. The peak is higher for group 4 and smaller for group 2. This is consistent with the number of differentially expressed genes found in each group.

- Run the analysis with and without batch in the design. Report how many genes are significant in both, and in one only.

| Comparaison | Significant in both | Only without batch | Only wuth batch |  
|-------------|---------------------|--------------------|-----------------|
|FSHD vs control|3498|3062|45|
|Group1 vs control|776|2374|10|
|Group2 vs control|179|187|30|
|Group3 vs control|1860|1949|29|
|Group4 vs control|5912|3703|194|

The number of significant genes decreased in all comparisons after batch correction.

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
 think of other than the disease.

In group 1, I found 786 differentially expressed genes after batch correction, including 736 upregulated and 50 downregulated genes.

None of the four DUX4 biomarkers were significantly differentially expressed.

Other factors could explain some of these differences, such as age, sex, muscle type or differences in tissue composition. For example, all control biopsies came from the quadriceps, while FSHD biopsies came from different muscles.

## Decisions I made

I kept all 43 samples, including the two outliers found in the PCA.

I tested the analysis with and without batch correction.

I kept the results with batch correction for the main analysis because batch seems to have an important effect on the results.

I did not include other covariates, but age, sex and muscle type could also influence gene expression.
