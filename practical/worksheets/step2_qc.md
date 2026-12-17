# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low-count gene filter | `>= 10` counts in `>= 9` samples | Default rule in `step2_qc_exploration.py`: `min_samples` equals the smallest condition group (`Control`, n = 9), removing low-count noise while retaining genes expressed across at least one group | 43 samples; 27,506 genes | 43 samples ; 19,198 genes (69.80% kept; 8,308 dropped, 30.20%) |

Does the paper state its thresholds? Quote them if it does, say so if it does not.

No. Materials and Methods ("RNA-Seq analysis", p. 484) list trimming (`Trimmomatic-0.32`), alignment (`Tophat-21.0/Bowtie2-2.2.6` to `hg38`), annotation (`GENCODE v24`), and counting (`GenomicAlignment::summarizeOverlap`, `IntersectionStrict`), but report neither a raw-count filtering threshold nor the number of top variable genes (`n_top`) or exact normalization used for PCA.

- **Do the four biomarker genes of the paper pass your filter?** Yes — all four are retained (`kept = True`):
Do the four biomarker genes of the paper pass your filter? Yes — all four are retained (`kept = True`):
  - `PRAMEF2` (`ENSG00000120952.4`): `True` 
- `PRAMEF2` (`ENSG00000120952.4`): True
  - `TRIM43` (`ENSG00000144015.4`): True
  - `KHDC1L` (`ENSG00000256980.4`): True
  - `LEUTX` (`ENSG00000213921.6`): True


## Exploration

Library sizes (`results/step2_qc/library_sizes.png`): sequencing depth varies roughly 4.5-fold (~17M in `32-0008` to ~80M in `01-0043`) and strongly tracks `char:batch` (Batch III ~60–80M, Batch I ~40–48M, Batch II ~17–41M, Batch IV ~20–30M). No sample was excluded based on library size.

Variance explained (`results/step2_qc/pca_variance.csv`, `n_top = 2000`):
- **PC1:** 64.79% (displayed as 65%)
- **PC2:** 11.24% (displayed as 11%) — **PC1 + PC2 cumulative: 76.04%**
- **PC3–PC10:** 3.78%, 3.07%, 2.00%, 1.74%, 1.47%, 1.28%, 1.06%, 0.86% (**PC1–PC10 cumulative: 91.29%**)

Figures (in `results/step2_qc/`):

- **PCA coloured by condition (`pca_by_condition.png`):** All 9 `Control` samples cluster tightly at the bottom-left (PC1 approx. -45 to -17, PC2 approx. -17 to 0). FSHD biopsies spread progressively toward positive PC1 and PC2, except for two extreme FSHD outliers isolated far bottom-right (approx. [123, -65] and [134, -53]).


- **PCA coloured by each technical variable (`pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`):** `instrument_model` (`Illumina HiSeq 2500`) and `tissue` (`muscle biopsy`) are constant across samples. In `pca_by_batch.png`, Batches III and IV overlap across the control/mild-FSHD region; Batch I (4 Group 4 + 1 Group 3) sits in the upper-right region alongside the 2 Batch III Group 4 samples, indicating that the upper-right cluster is driven primarily by Group 4 biology rather than Batch I alone. The two bottom-right outliers belong to Batch II and Batch IV, respectively.


- **PCA coloured by the authors' group (`pca_by_rnaseq_rank.png`, `n_top = 2000`):** Controls (`no value`, purple) sit at bottom-left, and FSHD groups 1 → 2 → 3 → 4 progress sequentially toward higher PC1 and PC2, with all 6 Group 4 biopsies (red) forming a tight upper-right cluster (PC1 ~35–76, PC2 ~21–32). Two Group 1 biopsies (blue) stand out sharply at bottom-right (~[123, -65], Batch II; ~[134, -53], Batch IV — consistent with `01-0037` and `32-0016` in Wang et al., 2019; confirm exact row IDs in `pca_scores.csv`), and two Group 3 biopsies (green, Batch II) are offset right (~[92, 10]) and downward (~[38, -10]) toward those outliers (consistent with `32-0009` and `32-0008`).
Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.


Compare your PCA with Figure 3 of the paper. The same or not, and why:

- **Variable separating samples on PC1 and PC2:** **PC1 (64.79%)** primarily separates Controls and low-activity FSHD from progressively higher `char:rnaseq.rank` groups (Groups 1 → 4) and pushes the two Group 1 outliers to the extreme right. **PC2 (11.24%)** separates the Group 4 / upper FSHD cluster (positive PC2) from the two extreme Group 1 outliers (negative PC2). `char:batch` is partially confounded with these axes because Batches I and II contain no controls, but Group 4 samples from Batches I and III co-cluster closely.


- **Sensitivity to `n_top` (500 vs. 2,000 variable genes):** Changing `n_top` from 500 to 2,000 shifts ~5–6 percentage points of variance from PC2 to PC1 (`n_top = 500`: PC1 = 59%, PC2 = 16%, sum = 75%; `n_top = 2000`: PC1 = 64.79%, PC2 = 11.24%, sum = 76.04%) and expands the axis scale (outliers move from ~[85, -49] / [91, -41] to ~[123, -65] / [134, -53]), while keeping the exact same sample structure, group ordering, Group 4 cluster, Group 1 outliers, and offset Group 3 samples.


- **Comparison with Figure 3 of the paper:** In Figure 3 of Wang et al. (2019), PC1 explains 38% and PC2 explains 14% (sum = 52%); `Group1_Control` sits on the left, FSHD groups 1–4 move progressively toward higher PC1 (with Group 4 at bottom-right), and Group 1 samples `01-0037` and `32-0016` sit as extreme outliers at top-right (with `32-0008` and `32-0009` offset nearby). My PCA reproduces this exact relative structure (with an expected PC2 sign flip, since PCA axis orientations are arbitrary), **except** that PC1+PC2 capture 76.04% instead of 52% (+24.04 percentage points; PC1 alone is 64.79% vs. 38%). This difference most likely stems from computing PCA on `log2(CPM + 1)` of the top 2,000 variable genes instead of `DESeq2`'s transformation on all genes (exact PCA gene selection and transformation are not specified in the paper). Verdict for Task 2: **Y (structure reproduced; variance percentages differ due to unspecified transformation/gene-selection parameters)**.


## Samples I excluded, and why

- **First run (bug detected in audit):** sample `01-0022-1` was silently dropped (42/43 samples in `library_sizes.png`) because `load_counts()` joined on `char:sample_id` (`01-0022`) instead of `title` (`01-0022-1`).
- **After switching `key = "title"`:** 43/43 samples retained and `01-0022-1` present in `pca_scores.csv` / `library_sizes.png`.

## Decisions I made

- Switched the join key in `scripts/step2_qc_exploration.py` from `char:sample_id` to `title` so sample `01-0022-1` is kept (43/43 samples).
- Kept the default low-count filter (`>= 10` counts in `>= 9` samples), which retains 19,198 / 27,506 genes (69.80%) including all four DUX4 biomarkers (`PRAMEF2`, `TRIM43`, `KHDC1L`, `LEUTX`).
- Used `n_top = 2000` most variable genes on `log2(CPM + 1)` for PCA after confirming that `n_top = 500` produces the same biological structure and outlier layout (PC1+PC2 = 75% vs. 76.04%).
- Retained `32-0008` (~17M counts) because depth remains adequate and reflects the lower sequencing depth of Batches II and IV.