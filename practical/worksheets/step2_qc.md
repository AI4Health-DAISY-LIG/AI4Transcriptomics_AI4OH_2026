# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Sample join | Match count columns to GEO records by `title` | By `sample_id`, column 01-0022-1 is lost; by `title` all 43 match. Same GSM record, second library kept by the authors (issue #22) | 43 columns | 43 samples (34 FSHD, 9 control) |
| Gene filter | >= 10 counts in >= 9 samples (9 = size of the smallest group) | Removes genes too low to test; a gene expressed only in part of the FSHD biopsies, like the DUX4 targets, can still pass | 27,506 genes | 19,258 genes |

Note: the deposited counts file holds 27,506 genes, not the 60,554 genes of GENCODE v24: the authors already removed genes before deposit, and the paper does not say how.

Does the paper state its thresholds? Quote them if it does, say so if it does not.
No. The Methods describe alignment and counting (TopHat 2.1.0 / Bowtie2, GENCODE v24, summarizeOverlaps IntersectionStrict) but give no gene filter, no sample filter and no PCA settings.

Do the four biomarker genes of the paper pass your filter?
Yes, all four (`gene_filter.txt`): LEUTX >= 10 counts in 10 FSHD samples, KHDC1L in 20, PRAMEF2 in 17, TRIM43 in 14; none reaches 10 counts in any control.

Library sizes (`library_sizes.png`): 17.6 M (32-0008) to 80.2 M (01-0043), median 59.8 M, a 4.5-fold range: normalisation is needed; no library is small enough to exclude.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: `pca_by_condition.png`. The 9 controls form a tight group at low PC1 (-45 to -17); FSHD biopsies spread along PC1 and PC2.
- PCA coloured by each technical variable: `pca_by_batch.png`, `pca_by_site.png` (site from the id prefix), `pca_by_instrument_model.png`, `pca_by_tissue.png` (constant). PC1 differs by batch (median I 46, II 38, III -23, IV -23; Kruskal-Wallis p = 0.006) and by site (p = 0.01), but batch I is mostly group 4 and all controls are Rochester: these effects cannot be separated from the disease.
- PCA coloured by the authors' group (`rnaseq.rank`): `pca_by_rnaseq_rank.png`. Controls and group 1 overlap; groups 2, 3, 4 lie further and further away; group 4 sits at high PC2.

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.
PC1 (63.9 %): controls versus FSHD, with a gradient of disease severity (FSHD only, Spearman with pathology score rho = 0.54, with RNA-seq score 0.50, with fat fraction 0.49), stretched by the two group 1 outliers 01-0037 and 32-0016 at the far end. PC2 (11.2 %): the authors' group and DUX4 score (rho = 0.75 with `rnaseq.score`, 0.70 with pathology), separating group 4 (high PC2) from the two outliers (low PC2). Age is not associated (rho 0.13 and 0.05). The picture is the same with 500, 2000 or 5000 genes (`pca_ntop_check.csv`: PC1 58 to 65 %).

Compare your PCA with Figure 3 of the paper. The same or not, and why:
Same structure: controls cluster together, FSHD groups 1 to 4 are progressively further away, and the same two samples, 01-0037 and 32-0016, stand apart, as the authors note. 32-0008 is also off the main trend in both. Different numbers: PC1 38 % and PC2 14 % in the paper against 64 % and 11 % here. The paper does not state the transformation or the number of genes used; DESeq2's plotPCA default (rlog or vst, top 500 genes) is my guess, not documented. I use log2 CPM + 1 on the top 2000 variable genes, which weighs the two extreme outliers more. Signs of the axes are arbitrary.

## Samples I excluded, and why

- None. 01-0037 and 32-0016 are biological outliers, not technical failures: normal library sizes, and the paper shows they carry an extracellular matrix, immune and adipocyte signature (Table S3; 32-0016 has a fat fraction of 0.43). The authors keep them. 32-0008 has the smallest library (17.6 M) but is still well above a level that would justify exclusion.

## Decisions I made

- Join counts to metadata by `title` (keeps 01-0022-1; issue #22).
- Gene filter >= 10 counts in >= 9 samples; checked that the four biomarkers pass.
- PCA on log2 CPM + 1, top 2000 variable genes; checked 500 and 5000 give the same picture.
- Added the recruitment site (id prefix) as a colouring variable, because all controls come from one site.
- Keep all 43 samples. Batch and site are confounded with the condition and the groups; I test batch as a covariate in step 3, site cannot be separated from being a control.