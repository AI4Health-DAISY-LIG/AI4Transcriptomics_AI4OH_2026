# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low-count gene filter | At least 10 raw counts in at least 9 samples | Nine is the size of the smaller condition group. Lowering the threshold to 5 counts gave a similar overall PCA pattern with the same 2,000-gene setting. At 10 counts, all four biomarkers passed. Raising the threshold to 20 excluded LEUTX (ENSG00000213921.6). | 43 samples, 27,506 genes | 43 samples, 19,258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.
I did not find an explicit low-count gene filter for the PCA in the article’s Methods or Figure 3 legend. The Methods describe filtering sequencing reads before alignment. In a preprocessing script from the authors’ R repository, I found a gene-level rule that retained genes with more than 20 total raw counts across the included samples. I could not confirm from that script alone which expression matrix was used for Figure 3 or what I did wwrong in terms of translating the R code into Python

Do the four biomarker genes of the paper pass your filter? 
Yes. LEUTX, KHDC1L, TRIM43 and PRAMEF2 all passed the main filter. LEUTX (ENSG00000213921.6) failed when I required at least 20 counts in at least 9 samples. It passed the authors’ total-count rule when I applied that rule to the 43 deposited samples.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: [Condition](../results/step2_qc/pca_by_condition.png)
- PCA coloured by each technical variable: [Batch](../results/step2_qc/pca_by_batch.png), [instrument model](../results/step2_qc/pca_by_instrument_model.png), [tissue of sampling](../results/step2_qc/pca_by_tissue.png)
- PCA coloured by the authors' group (`rnaseq.rank`): [RNA-seq rank](../results/step2_qc/pca_by_rnaseq_rank.png)

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.


With the 2,000 most variable genes, PC1 explained about 64% of the variance and PC2 about 11%. In the PCA coloured by RNA-seq rank, controls were concentrated at one end of PC1 and FSHD group 4 was farther away, with overlap among the intermediate groups. In the 5,000-gene sensitivity run, PC2 set two FSHD group 1 biopsies apart from the other samples. Instrument model and the recorded tissue category were identical for all samples.
My PCA partly reproduced Figure 3. In the 1,000- and 5,000-gene sensitivity runs, the controls clustered near one end of PC1 and FSHD group 4 was farther away, with overlap among intermediate groups. In the 5,000-gene run, I checked pca_scores.csv and confirmed that the two isolated group 1 points were 01-0037 and 32-0016, the same biopsies highlighted in the paper. With 2,000 genes, my PC1 and PC2 explained about 64% and 11%, compared with 38% and 14% in Figure 3. My PCA used log2(CPM + 1), and I could not verify the exact PCA input used for the published figure. The difference in explained variance persisted across the gene-set sizes I tested.
Compare your PCA with Figure 3 of the paper. The same or not, and why:

## Samples I excluded, and why

- No samples were excluded. Matching by GEO title retained all 43 samples. I kept 01-0037 and 32-0016 because their separation in the PCA alone did not establish a quality problem, and the same two biopsies were highlighted in Figure 3.

## Decisions I made

- I matched the count columns to the GEO metadata using title. This gave 43 exact matches, compared with 42 for char:sample_id. In particular, 01-0022-1 in the count matrix matched the GEO title, while the sample ID field contained 01-0022.
- I applied the authors’ rule of more than 20 total raw counts per gene to the 43 deposited samples. All 27,506 genes passed, compared with 19,258 under my main filter. Both PCA runs selected the 2,000 most variable genes from their respective eligible sets. After matching samples by GEO title, the Pearson correlations between the two runs exceeded 0.999998 for both PC1 and PC2. All 43 biopsies retained the same nearest neighbour in the PC1–PC2 plane, and biopsies 01-0037 and 32-0016 remained the most extreme on PC2. Controls clustered at the same end of PC1, with partial overlap with FSHD in both runs.
- I kept the 10-count, 9-sample rule for the main analysis. It retained 19,258 genes, including all four biomarkers, while preserving the overall PCA pattern I observed with the more permissive threshold of 5 counts per sample.
- I kept the 2,000 most variable genes for the main PCA. The 1,000- and 5,000-gene runs showed a similar overall pattern by RNA-seq rank, although the percentages of variance explained changed.


[Authors’ R scripts](https://github.com/chaochaowong/FSHD-Biopsy-RNA-seq/tree/90cd343b3d60a696a35041a33015131ab9908164/scripts) ·
[My sensitivity analysis script](../scripts/step2_qc_r_filter.py) ·
[Genes retained](../results/step2_qc_r_filter/gene_filter.txt) ·
[PCA variance](../results/step2_qc_r_filter/pca_variance.csv)