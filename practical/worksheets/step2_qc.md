*# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low-count genes | >= 10 counts in >= 5 samples | The filtered counts are the input of step 3, so a gene removed here can't be tested later. In step 3 I compare each FSHD group to the controls, and the smallest group has 5 biopsies (group 2). With >= 5 samples, a gene expressed only in that group is kept. | 43 samples, 27,506 genes | 43 samples, 20,455 genes |
| Samples | none removed | See below | 43 | 43 |

Does the paper state its thresholds? Quote them if it does, say so if it does not.

No. The main text gives no rule for removing low-count genes and no minimum
About the library size: I couldn't copy their filter, so I chose my own.

Do the four biomarker genes of the paper pass your filter?

Yes, all four. They are expressed only in FSHD biopsies, mostly in groups 3 and 4, and never reach 10 counts in a control. Number of samples with >= 10 counts: KHDC1L 20, PRAMEF2 17, TRIM43 14, LEUTX 10. The default rule (>= 9 samples, the size of the control group) would have kept LEUTX by only one sample. So I set the rule to 5 samples, the size of the smallest FSHD group (group 2), so that a gene expressed in only one group is kept.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: `pca_by_condition.png`
- PCA coloured by each technical variable: `pca_by_batch.png`,
  `pca_by_instrument_model.png`, `pca_by_tissue.png`
- PCA coloured by the authors' group (`rnaseq.rank`): `pca_by_rnaseq_rank.png`
- Library sizes: `library_sizes.png`

The PCA uses log2 CPM of the 500 most variable genes.

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

**PC1 (58%)**: the condition and the authors' groups. The controls are on the left, then groups 1 and 2, and group 4 is on the right. Within FSHD, PC1 follows the pathology score (Spearman 0.53) but not age (0.09), so PC1 reflects how affected the muscle is.

**PC2 (16%)**: no variable I can name. It mostly separates two biopsies, 01-0037 and 32-0016, from all the others. The paper also calls them outliers.

**Technical variables**: batch doesn't explain PC1, since batch III covers the whole range. But batch I has 4 of the 6 group 4 biopsies and no controls, so part of the group 4 effect could be batch. Library sizes range from 17.6 to 80.2 million counts, and CPM corrects for this.

Compare your PCA with Figure 3 of the paper. The same or not, and why:

The overall picture is the same as Figure 3: controls on the left, group 4 on the right, and 01-0037 and 32-0016 apart. The percentages differ (paper 38% / 14%, I've got 58% / 16%) because the method is not the same: Figure 3 seems to come from DESeq2's plotPCA() on rlog or VST counts, while I use log2 CPM. With VST I get 47% / 17%, closer to the paper

## Samples I excluded, and why

None. I keep all 43 samples. The paper calls 01-0037 and 32-0016 outliers but doesn't say they were removed, and their library sizes are normal. Removing them would change the data without a clear reason. In step 3, I will check whether they change the results.

## Decisions I made

**Filter**: ≥ 10 counts in ≥ 5 samples (20,455 genes), so that genes expressed in only one FSHD group are kept.
**PCA**: 500 most variable genes, like DESeq2's plotPCA(). Other numbers give the same picture.
**No sample removed**.
**For step 3**: batch I is almost only group 4, so batch could bias that group.
