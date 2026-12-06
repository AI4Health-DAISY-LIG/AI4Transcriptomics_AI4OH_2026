# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| low-count genes | >= 10 counts in >= 9 samples | 9 is the smallest group (controls) | 43 samples, 27506 genes | 43 samples, 19258 genes |

The paper does not state any filtering threshold.

The four biomarker genes (LEUTX, KHDC1L, PRAMEF2, TRIM43) pass the filter.

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: controls are on the left, FSHD samples spread to the right on PC1.
- PCA coloured by each technical variable: batches I and II are on the right with FSHD, batches III and IV are mixed. Batch overlaps with condition.
- PCA coloured by the authors' group (`rnaseq.rank`): rank 1 to 4 move from left to right on PC1. Rank 4 is at the top right and two rank 1 outliers are at the bottom right.

PC1 explains 64% of the variance (condition and `rnaseq.rank`). PC2 explains 11% (no clear variable).

Compare your PCA with Figure 3 of the paper. The same or not, and why:

- Similar pattern (controls left, groups 1 to 4 moving right, 2 group 1 outliers). Variance differs (64%/11% vs 38%/14%) because we used log2 CPM on top 2000 genes, and PC2 is flipped.

## Samples I excluded, and why

- No sample was excluded: `data/processed/metadata.csv` has all 43 samples (34 FSHD, 9 controls), the same numbers as the paper (RNA-seq on 34 FSHD and 9 control biopsies).
- `01-0022-1` is kept. It is the second library of participant 01-0022 (GEO GSM3186680 has title `01-0022-1` and sample_id `01-0022`). The authors kept this library and plot it in Figure 3 of the paper.
- All 43 samples have normal library sizes (17.6M to 80.2M counts in `library_sizes.png`).

## Decisions I made

- Kept `min_count = 10` and `min_samples = 9` (controls count). Genes went from 27506 to 19258.
- Kept `n_top = 2000` for PCA.
- Changed the sample join in `scripts/step2_qc_exploration.py` (line 40) from `char:sample_id` to `title`. The default dropped `01-0022-1` (42 samples); `title` matches 43/43 and keeps it. This is the same decision as in `worksheets/step1_audit.md`.
