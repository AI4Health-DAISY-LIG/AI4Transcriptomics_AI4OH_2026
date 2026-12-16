# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): I used "data/processed/counts_filtered.csv" from Step 2. I kept genes with at least 10 counts in at least 9 samples. After filtering, I had 19,258 genes and 43 samples. I used raw counts for PyDESeq2.

Design formula: I first tested the designs "condition" and "group" without batch. Then, I tested "batch + condition" and "batch + group" After comparing the results, I decided to keep the designs with batch.

Covariates included and why, or why not: I included the batch because in Step 1, I noticed that batches I and II only contained FSHD samples. In Step 2, the PCA also suggested a possible batch effect. I therefore decided to include the batch to reduce its influence on the results.

Covariates you wanted and could not include, and why: Age and sex because they can influence gene expression. However, this information is missing for the 9 control samples so I could not include these variables in the model

Number of samples per group: 
| Group | Number of samples |
|-------|-------------------|
| Control | 9 |
| G1 | 10 |
| G2 | 5 |
| G3 | 13 |
| G4 | 6 |
| Total | 43 |

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19258|3543|2829|714|
| Group 1 vs Control |19258|786|736|50|
| Group 2 vs Control |19258| 209 |194 | 15|
| Group 3 vs Control | 19258| 1888 | 1509|379 |
| Group 4 vs Control | 19258|6106 |3657 | 2449 |

Figures: MA plots, volcano plots and p-value histograms are available in `results/step3_de_with_batch/`

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:
I chose the FSHD vs Control comparison because it compares all FSHD samples with the control samples

| Gene | log2FoldChange | padj |
|------|----------------|------|
| COMP | 7.6983 | 1.4876e-11 |
| CDKN1A | 3.2735 | 3.0437e-09 |
| PLA2G2A | 5.9689 | 9.2623e-08 |
| PRG4 | 4.6680 | 9.2623e-08 |
| TNC | 3.3529 | 1.1469e-07 |
| TNMD | 5.1142 | 1.4849e-07 |
| EPB41L3 | 1.6422 | 3.4293e-07 |
| MYL4 | 3.9197 | 2.4585e-06 |
| TNFAIP6 | 1.7521 | 2.5492e-06 |
| CTGF | 2.1113 | 2.5492e-06 |

![Top 10 genes](../results/step3_de_with_batch/top10_genes.png)
I noticed that all 10 genes have a positive log2 fold change, meaning that they are upregulated in FSHD samples compared to controls. COMP has the highest log2 fold change among these 10 genes
## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?
All five histograms show a peak near 0, followed by a gradual decrease and a relatively flat distribution. I noticed that Group 4 has the strongest peak, while Group 2 has the smallest one. This is consistent with the number of significant genes found in each group

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

 | Comparison | Both | Only without batch | Only with batch |
|------------|------|--------------------|-----------------|
| FSHD vs Control | 3498 | 3059 | 45 |
| Group 1 vs Control | 776 | 2370 | 10 |
| Group 2 vs Control | 179 | 187 | 30 |
| Group 3 vs Control | 1859 | 1949 | 29 |
| Group 4 vs Control | 5912 | 3703 | 194 |

I noticed that the number of significant genes decreased in all groups after including the batch. The largest relative decrease was in Group 1, from 3146 to 786 genes, which represents a decrease of 75%. This shows that the batch has an important influence on the results

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease
After batch adjustment, I found 786 significant genes in Group 1 compared to controls, with 736 upregulated and 50 downregulated genes.
These differences could be explained by several factors:

- Technical differences between batches.
- Differences in age and sex.
- Differences in the cellular composition of the biopsies.

These are possible explanations, but I cannot confirm them with the available data.

## Decisions I made

- I kept all 43 samples and used the filtered raw counts from Step 2.
- I used an adjusted p-value threshold of 0.05.
- I tested both designs and decided to keep the one with batch adjustment.
- I saved the results in two different folders to compare both designs.
- I chose FSHD vs Control for the top 10 genes and created a bar plot to visualize the results.

I also noticed a possible circularity bias. The authors defined the FSHD groups using the expression of DUX4 target genes. Testing these same genes afterwards can introduce a bias because some differences are already expected from the way the groups were created.
