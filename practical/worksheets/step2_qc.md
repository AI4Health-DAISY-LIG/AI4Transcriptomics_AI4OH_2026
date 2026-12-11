# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
Low count gene expression filter | At least 10 raw counts in at least 9 samples | Nine is the size of the smaller condition group. Applying the same 9 sample requirement with a threshold of 12 retained just over 18,000 genes. I chose 10 to retain more genes with modest expression. | 43 samples and 27,506 genes | 43 samples and 19,258 genes |


Does the paper state its thresholds? Quote them if it does, say so if it does not.
No, the paper doesn't state its thresholds. The paper describes read trimming, alignment and gene counting, but it does not specify a low count gene filter or how many genes were used for the PCA in Figure 3.

Do the four biomarker genes of the paper pass your filter? 
Yes. LEUTX, KHDC1L, PRAMEF2 and TRIM43 all passed the filter.
LEUTX was closest to the cutoff, with one more qualifying sample than the required minimum of nine.

| Biomarker | Samples with at least 10 raw counts |
|-----------|--------------------------------------|
| LEUTX | 10/43 |
| TRIM43 | 14/43 |
| PRAMEF2 | 17/43 |
| KHDC1L | 20/43 |

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: `results/step2_qc/pca_by_condition.png`
- PCA coloured by each technical variable: `results/step2_qc/pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`
- PCA coloured by the authors' group (`rnaseq.rank`): `results/step2_qc/pca_by_rnaseq_rank.png`

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

In my main PCA using the 2,000 most variable genes, PC1 explained about 64% of the variance. The authors' group (`rnaseq.rank`) showed partial separation along PC1. Most G1 samples were on the left, while G4 samples tended to have higher PC1 scores. G2 and G3 overlapped with other groups.

PC2 explained about 11% of the variance. No single variable clearly separated the samples along PC2. G4 tended to have higher PC2 scores, and two G1 samples stood out with very low scores.

**Compare your PCA with Figure 3 of the paper. The same or not, and why?**

My PCA showed a similar overall pattern to Figure 3. Higher ranked groups generally lay farther from the cluster of unranked samples, and two G1 samples stood apart from the rest of their group. The proportions of variance explained differed. My PCA used log₂(CPM + 1) and the 2,000 most variable genes. Differences in gene filtering, gene selection or the expression transformation could explain the discrepancy. The paper does not fully specify the PCA input for Figure 3.

**Comparison with 500 and 5,000 genes**

| Number of most variable genes | PC1 | PC2 |
| 500 | 58% | 16% |
| 2,000 | 64% | 11% |
| 5,000 | 65% | 9% |

Changing the number of genes affected the variance explained by each axis, but the overall sample pattern was similar across the three runs. G4 generally lay to the right of most G1 and unranked samples, and two G1 points stood out in the lower right in all three plots. I kept 2,000 genes for the main analysis because these visual findings were consistent when I used fewer or more genes.

## Samples I excluded, and why

-None. I joined the count columns to the GEO metadata using `title`, which matched all 43 samples. This retained the FSHD sample `01-0022-1`, which would have been dropped if I had joined on `char:sample_id`.

## Decisions I made

- I used GEO `title` as the join key because it matched all 43 count columns.
- I kept the threshold of at least 10 raw counts in at least 9 samples. It retained 19,258 genes, including all four biomarkers.
- I kept the 2,000 most variable genes for the main PCA. I used the 500  and 5,000 gene runs to check how the PCA changed with the number of genes.
