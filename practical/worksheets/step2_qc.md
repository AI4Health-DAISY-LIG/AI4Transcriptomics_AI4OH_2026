# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Sample join (`load_counts`) | Join on GEO `title` with strict assertion (0 dropped) | `char:sample_id` drops `GSM3186680` (`01-0022` vs `01-0022-1`); `title` aligns all 43/43 samples | 43 samples | 43 samples |
| Low-count gene filter | `>= 10` raw counts in `>= 5` samples | `n=5` is the smallest FSHD subgroup tested in Step 3 (Group 2 = 5; Group 4 = 6). Default `min_samples=9` risks dropping Group-4-only DUX4 targets and puts `LEUTX` (10/43 samples >= 10) right on the threshold | 27,506 genes × 43 samples | 20,455 genes × 43 samples |

- **Does the paper state its thresholds?** No. Wang et al. (2019) (*Materials and Methods — RNA-Seq analysis*) do not state any low-count gene-filtering threshold, even though the deposited count matrix (27,506 genes) is already pre-filtered from GENCODE v24's 60,554 genes.
- **Do the four biomarker genes of the paper pass your filter?** Yes — all 4 pass (`results/step2_qc/gene_filter.txt`): `KHDC1L` (20/43 samples >= 10), `PRAMEF2` (17/43), `TRIM43` (14/43), and `LEUTX` (10/43). All 4 also pass under the stricter default `min_samples=9` (19,258 genes), though `LEUTX` only barely clears it.

## Exploration

Figures (in `results/step2_qc/`):

- **Library sizes (`library_sizes.png`):** Bimodal across batches (~17.6M to 80.2M counts): Batch III median = **71.8M** (59.8–80.2M), Batch I = **42.3M**, Batch II = **30.8M**, Batch IV = **28.0M**. Because 6/9 Controls are in Batch III, Control median depth (74.3M) is higher than FSHD (46.2M). No sample has a collapsed library (<17M), so all 43 samples are kept.
- **PCA coloured by condition (`pca_by_condition.png`):** Controls cluster tightly in the bottom-left (`PC1` −45 to −17, `PC2` −17 to 0); FSHD biopsies spread up and right across `PC1` and `PC2`, with two extreme outliers in the bottom-right.
- **PCA coloured by each technical variable (`pca_by_batch.png`, `pca_by_instrument_model.png`, `pca_by_tissue.png`):** `instrument_model` and `char:tissue` have a single level in GEO (`Illumina HiSeq 2500`, `muscle biopsy`). `char:batch` does **not** create isolated batch-only clusters (Batches III and IV intermix on the left), but Batch I sits almost entirely in the upper-right because 4/5 of its biopsies are Group 4 FSHD — confirming batch–severity confounding rather than clean orthogonal batch clusters.
- **PCA coloured by the authors' group (`pca_by_rnaseq_rank.png`):** Controls (`no value`) and FSHD Groups 1 → 2 → 3 → 4 separate progressively along the diagonal (increasing `PC1` and `PC2`), with Group 4 clustered at the top (`PC2` +20 to +32). Two Group 1 biopsies sit far in the bottom-right outlier corner: **`32-0016`** (`PC1 = +133.9, PC2 = -52.8`, Batch IV, fat fraction 0.43, T1 = 3, STIR = 2) and **`01-0037`** (`PC1 = +122.7, PC2 = -65.3`, Batch II).

- **Variables driving PC1 and PC2:**
  - **PC1 explains 63.8% of variance** (`results/step2_qc/pca_variance.csv`): tracks global transcriptional remodeling / pathology & fat/non-muscle infiltration (`Spearman r_s = 0.539` with `path.score`, `0.501` with `rnaseq.score`, `0.491` with `fat.fraction`, and `-0.391` with library size), strongly stretched by the two Group 1 outliers (`32-0016`, `01-0037`).
  - **PC2 explains 11.2% of variance:** strongly separates **DUX4 biomarker activity and histopathology** (`r_s = 0.754` with `rnaseq.score`, `r_s = 0.699` with `path.score`), placing Group 4 at positive PC2 and the two DUX4-negative ECM/fat-rich outliers (`32-0016`, `01-0037`) at strongly negative PC2.
- **Sensitivity to `n_top` (`results/step2_qc/pca_ntop_sensitivity.csv`):** Virtually unchanged across `n_top = 500, 2000, 5000, 20455 (all)`: `|r(PC1)| >= 0.995` and `|r(PC2)| >= 0.984` vs. `n_top = 2000`.
- **Comparison with Figure 3 of the paper:** **Reproduced.** Wang et al. (2019, Fig. 3) report Controls clustered together, FSHD Groups 1–4 progressively separated from Controls, and specifically flag **`01-0037` and `32-0016`** as the two Group 1 outliers separated from the rest of Group 1 — matching our `pca_by_rnaseq_rank.png` directly (minor axis rotation/scaling differences are expected because the paper used all/DESeq2-transformed counts rather than top-2,000 log2 CPM).

## Samples I excluded, and why

- **None (0 excluded; all 43/43 samples kept).** Sample `01-0022-1` (`GSM3186680`) was rescued by joining on GEO `title`. The two PCA outliers (`01-0037`, `32-0016`) have adequate library sizes (25.8M and 20.0M counts) and represent real biological variation explicitly analyzed by Wang et al. (2019, Figs. 3–5: ECM, immune, and adipocyte enrichment), so excluding them would distort the comparison with the paper.

## Decisions I made

- Fixed `load_counts()` in `scripts/step2_qc_exploration.py` to join on GEO `title` and raise a `ValueError` if any count column fails to match (replacing the silent drop of `01-0022-1`).
- Set low-count filtering to `>= 10` raw counts in `>= 5` samples (`20,455 / 27,506` genes kept), justified by the smallest tested subgroup size (Group 2, `n = 5`) and verified to retain all 4 DUX4 biomarkers.
- Kept `n_top = 2000` for PCA after confirming PC1/PC2 stability across 500 to all 20,455 genes (`results/step2_qc/pca_ntop_sensitivity.csv`).
- Retained all 43 samples, including `01-0037` and `32-0016`, for Step 3.
