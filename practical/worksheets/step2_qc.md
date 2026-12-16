# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Sample–metadata join | Match count columns on GEO `title` (instead of default `char:sample_id`) | `results/step1_audit/counts_header_check.txt` shows `title` matches 43/43 samples, whereas `char:sample_id` drops `01-0022-1` (`GSM3186680`, where `char:sample_id` is `01-0022`) | 43 samples, 27,506 genes | 43 samples, 27,506 genes |
| Library-size QC | Retain all samples (no hard cutoff triggered; range 17.60M–80.23M counts) | All 43 libraries have >= 17.6M counts (lowest: `32-0008` at 17.60M, `32-0016` at 19.98M; highest: `01-0043` at 80.23M). Depth varies strongly by `char:batch` (Batch III median 71.81M vs Batch IV 27.98M), so library size is normalized via CPM/DESeq2 size factors rather than dropping shallow batches | 43 samples, 27,506 genes | 43 samples, 27,506 genes |
| Low-count gene filter | `>= 10` raw counts in `>= 5` samples | Follows standard RNA-seq filtering using the smallest analytical subgroup in Step 3 (`Group 2`, n = 5; `Group 4`, n = 6). Removes near-zero noise while retaining subgroup-specific genes (e.g., DUX4 targets expressed mainly in Groups 3–4) that stricter cutoffs like `min_samples = 9` (19,258 genes kept, where `LEUTX` barely passes at 10/43) risk excluding | 43 samples, 27,506 genes | 43 samples, 20,455 genes (74.4%) |

- **Does the paper state its thresholds?** No. Neither the paper's Materials and Methods (*RNA-Seq analysis*) nor GEO `data_processing` states a low-count filtering threshold for PCA or DESeq2. However, the deposited raw counts matrix (`GSE115650_biopsy_genecounts.csv.gz`) contains only 27,506 rows out of the 60,554 genes in GENCODE v24, showing that an undocumented pre-filter was already applied before deposition.
- **Do the four biomarker genes of the paper pass your filter?** Yes — all four pass (`results/step2_qc/gene_filter.txt`):
  - `LEUTX` (`ENSG00000213921.6`): `>= 10` counts in **10/43** samples (`kept=True`)
  - `KHDC1L` (`ENSG00000256980.4`): `>= 10` counts in **20/43** samples (`kept=True`)
  - `PRAMEF2` (`ENSG00000120952.4`): `>= 10` counts in **17/43** samples (`kept=True`)
  - `TRIM43` (`ENSG00000144015.4`): `>= 10` counts in **14/43** samples (`kept=True`)

## Exploration

Figures (in `results/step2_qc/`):

- Library sizes: `results/step2_qc/library_sizes.png`
- PCA coloured by condition: `results/step2_qc/pca_by_condition.png`
- PCA coloured by each technical variable: `results/step2_qc/pca_by_batch.png`, `results/step2_qc/pca_by_instrument_model.png`, `results/step2_qc/pca_by_tissue.png`
- PCA coloured by biological & clinical/pathology variables: `results/step2_qc/pca_by_gender.png`, `results/step2_qc/pca_by_age.png`, `results/step2_qc/pca_by_rnaseq_score.png`, `results/step2_qc/pca_by_path_score.png`, `results/step2_qc/pca_by_stir.png`, `results/step2_qc/pca_by_t1.png`, `results/step2_qc/pca_by_fat_fraction.png`, `results/step2_qc/pca_by_active.png`, `results/step2_qc/pca_by_inflam.png`
- PCA coloured by the authors' group (`rnaseq.rank`): `results/step2_qc/pca_by_rnaseq_rank.png`

**Variance explained (`results/step2_qc/pca_variance.csv`, top 2,000 variable genes on log2 CPM):**
- **PC1:** **63.8%** (`0.6381`)
- **PC2:** **11.2%** (`0.1117`) — PC1 + PC2 together explain **75.0%** of variance (PC3: 3.8%).

**What separates the samples on PC1 and PC2:**
- **PC1 (63.8%):** Separates **condition / overall FSHD transcriptomic remodeling**. All 9 Controls cluster tightly at the negative end (median PC1 = `-42.8`), while FSHD samples shift progressively rightward across the authors' groups (median PC1: G1 `-17.3`, G2 `-10.3`, G3 `-4.1`, G4 `+44.2`; Spearman correlation with `path.score` = `0.54`, `rnaseq.score` = `0.50`, `fat.fraction` = `0.49`). The extreme positive end of PC1 is driven by two Group 1 outliers (`32-0016` at `+133.9`, `01-0037` at `+122.7`) and a severe-pathology Group 3 sample (`32-0009` at `+91.8`, `path.score = 10`). Technical variables do not drive PC1: `instrument_model` and `char:tissue` are constant in GEO, and Batches III and IV overlap closely across controls and FSHD despite a ~2.5× difference in sequencing depth (Batch I sits high on PC1/PC2 only because 4 of its 5 samples are Group 4). Neither `char:gender` nor `char:age` separates samples along PC1 or PC2 within FSHD (`|Spearman with age| <= 0.13`).
- **PC2 (11.2%):** Primarily separates samples by the **authors' DUX4 biomarker score and group** (`char:rnaseq.score` Spearman = `0.75`, `char:rnaseq.rank` Spearman = `0.72`, `char:path.score` Spearman = `0.70`). High-DUX4 Group 4 biopsies cluster at the top (median PC2 = `+28.4`), Controls sit below (`-13.2`), and the two DUX4-negative Group 1 outliers (`01-0037` at `-65.3`, `32-0016` at `-52.8`) separate sharply downward.
- **Sensitivity to `n_top` (`results/step2_qc/pca_ntop_sensitivity.csv`):** Varying `n_top` across 500, 1,000, 2,000, 5,000, and all 20,455 filtered genes leaves the global geometry unchanged (PC1 = 58.1%–64.6%, PC2 = 7.7%–15.6%, Spearman(PC2, `rnaseq.score`) = 0.70–0.79, with `01-0037` and `32-0016` always the same two outliers). Thus `n_top = 2000` is a stable choice.

**Comparison with Figure 3 of the paper:**
- **Qualitatively reproduced:** Just as in Figure 3 of Wang et al. (2019), the 9 Controls cluster tightly together, FSHD Groups 1 → 2 → 3 → 4 diverge progressively from Controls along the main trajectory, and the **exact same two Group 1 biopsies (`01-0037` and `32-0016`) appear as prominent outliers** far from both Controls and the rest of Group 1 (matching the paper's observation that both exhibit strong ECM, immune/inflammatory, and—for `32-0016`—adipocyte gene expression despite undetectable DUX4 biomarkers).
- **Expected quantitative differences:** Axis orientation (sign) and exact variance percentages differ slightly because Figure 3 in the paper used "total RNA sequencing data" (presumably DESeq2 `rlog`-transformed counts in R, with undocumented gene filtering and `n_top`) rather than `log2(CPM + 1)` on the top 2,000 variable genes.

## Samples I excluded, and why

- **None (0 samples excluded; all 43 biopsies retained):**
  - `01-0022-1` (`GSM3186680`) was retained after fixing the metadata join key to `title`.
  - No sample failed sequencing depth QC (all 43 libraries have 17.6M–80.2M counts).
  - The two Group 1 PCA outliers (`01-0037` in Batch II, 25.86M; `32-0016` in Batch IV, 19.98M) were **not excluded**: they belong to different sequencing batches, have adequate read depth, and represent documented biological pathology (ECM/inflammation/fat infiltration highlighted in Wang et al., Figs. 3–5) rather than technical artifacts.

## Decisions I made

- **Join on `title` instead of `char:sample_id`** in `scripts/step2_qc_exploration.py` so all 43 biopsies (including `01-0022-1` / `GSM3186680`) enter QC and Step 3.
- **Filter genes at `>= 10` counts in `>= 5` samples** (keeping 20,455 / 27,506 genes) to match the smallest Step 3 subgroup (`Group 2`, n = 5) and safely retain all four DUX4 biomarkers (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`).
- **Keep `n_top = 2000` for PCA** after confirming via `results/step2_qc/pca_ntop_sensitivity.csv` that `n_top` from 500 to all 20,455 genes yields the same clustering and outliers.
- **Retain all 43 samples** (including outliers `01-0037` and `32-0016`) for Step 3 differential expression, while noting that `char:batch` is strongly tied to library size and Group 4 membership and therefore must be tested as a covariate in Step 3.
