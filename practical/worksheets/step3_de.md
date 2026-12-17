# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): `data/processed/counts_filtered.csv` (20,455 genes × 43 samples, aligned on GEO `title` so all 43/43 samples are retained, including `GSM3186680` / `01-0022-1`; filtered in Step 2 to genes with raw count ≥ 10 in ≥ 5 samples, matching the smallest analyzed FSHD subgroup G2 = 5 and retaining all four DUX4 biomarkers).

Design formula: `~ batch + condition` (for pooled `FSHD_vs_Control`) and `~ batch + group` (for `G1_vs_Control`, `G2_vs_Control`, `G3_vs_Control`, `G4_vs_Control`), with `Control` as the reference level and `alpha = 0.05` (Benjamini–Hochberg adjusted p-values, PyDESeq2 v0.5.4).

Covariates included and why, or why not: `char:batch` (`I`, `II`, `III`, `IV`) is included as a technical covariate in the primary design. Step 1 (`results/step1_audit/crosstab_batch.csv`) showed severe batch imbalance (Batches I and II contain 5 FSHD biopsies each and 0 Controls; all 9 Controls sit in Batch III [6] and Batch IV [3]), and Step 2 (`results/step2_qc/library_sizes.png`) showed a 2.5× batch-linked shift in median library depth (Batch III = 71.8M reads vs. Batch IV = 28.0M reads). Including `batch` removes thousands of batch-associated false positives while keeping effect-size rank ordering almost unchanged (`Spearman r = 0.956–0.978` across contrasts). One important caveat: because Batches I and II contain zero controls, adjusting for batch also absorbs part of the true biological signal in Batch I (4 of 6 G4 biopsies + 1 G3) and Batch II (2 G1, 1 G2, 2 G3), reducing power and widening standard errors for contrasts involving those batches. Both `~ batch + <factor>` and `~ <factor>` are therefore compared directly in `results/step3_de/design_comparison.csv`.

Covariates you wanted and could not include, and why:
- **Anatomical muscle type** (`quadriceps` vs. `gastrocnemius` vs. `tibialis anterior` vs. `hamstring`): all 9 controls are quadriceps biopsies, whereas FSHD biopsies come from four different muscles (Wang et al. 2019, Results). Muscle type is completely absent from the GEO metadata (`char:tissue` is just `"muscle biopsy"` for all 43 samples).
- **Age** (`char:age`) and **sex** (`char:gender`): completely missing (`NA`) for all 9 controls on GEO (`results/step1_audit/missing_values.csv`), even though the paper reports large cohort-level imbalances (controls: mean age 35 yr [19–56], 67% female; FSHD: mean age 54 yr [20–75], 34–35% female).
- **Study site / biopsy needle** (Seattle vs. Rochester): all 9 controls were banked at Rochester, whereas FSHD biopsies came from both sites (18 each); site is absent from GEO.
- **Family relatedness**: controls include unaffected spouses, parents, and siblings of FSHD patients (non-independent observations), with no family ID deposited on GEO.

Number of samples per group:
- Condition model (`~ batch + condition`, n = 43): `Control = 9`, `FSHD = 34`.
- Group model (`~ batch + group`, n = 43): `Control = 9`, `G1 = 10`, `G2 = 5`, `G3 = 13`, `G4 = 6` (using the authors' deposited `char:rnaseq.rank`).

## Results

Primary design (`~ batch + condition` and `~ batch + group`, from `results/step3_de/summary.txt`):

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 20,455 | 3,602 | 2,895 | 707 |
| Group 1 vs Control | 20,455 | 771 | 723 | 48 |
| Group 2 vs Control | 20,455 | 207 | 192 | 15 |
| Group 3 vs Control | 20,455 | 1,899 | 1,529 | 370 |
| Group 4 vs Control | 20,455 | 6,241 | 3,822 | 2,419 |

Figures: MA plot, volcano plot, p-value histogram for all five contrasts in `results/step3_de/` (`ma_*.png`, `volcano_*.png`, `pvalue_histogram_*.png`).

Top 10 genes by adjusted p-value for `G4_vs_Control` (`results/step3_de/de_G4_vs_Control.csv`, `~ batch + group`):

| Rank | Ensembl ID | Gene symbol | baseMean | log2FoldChange | pvalue | padj |
|------|------------|-------------|----------|----------------|--------|------|
| 1 | `ENSG00000133101.9` | `CCNA1` | 98.03 | +8.39 | 3.86e-21 | 7.87e-17 |
| 2 | `ENSG00000232423.5` | `PRAMEF6` | 73.05 | +10.28 | 3.58e-20 | 3.65e-16 |
| 3 | `ENSG00000256980.4` | `KHDC1L` | 39.12 | +8.49 | 7.21e-20 | 4.89e-16 |
| 4 | `ENSG00000280267.3` | `PRAMEF26` | 74.91 | +10.56 | 5.17e-18 | 2.11e-14 |
| 5 | `ENSG00000229571.6` | `PRAMEF25` | 74.86 | +10.56 | 5.15e-18 | 2.11e-14 |
| 6 | `ENSG00000180532.10` | `ZSCAN4` | 34.74 | +7.25 | 4.01e-17 | 1.36e-13 |
| 7 | `ENSG00000270601.4` | `PRAMEF5` | 66.05 | +10.76 | 3.13e-16 | 9.10e-13 |
| 8 | `ENSG00000204501.6` | `PRAMEF15` | 60.85 | +10.30 | 1.29e-15 | 3.22e-12 |
| 9 | `ENSG00000198336.9` | `MYL4` | 342.49 | +6.90 | 1.42e-15 | 3.22e-12 |
| 10 | `ENSG00000157765.11` | `SLC34A2` | 29.98 | +9.60 | 6.98e-15 | 1.29e-11 |

*(Note: in `FSHD_vs_Control`, the top hits are extracellular matrix / inflammation genes rather than DUX4 targets because 10/34 FSHD biopsies are in Group 1: `COMP` [LFC +7.70, padj 1.58e-11], `CDKN1A` [+3.27, 3.22e-09], `PRG4` [+4.67, 9.83e-08], `PLA2G2A` [+5.97, 9.83e-08], `TNC` [+3.35, 1.21e-07], `TNMD` [+5.11, 1.58e-07].)*

## Checks

- **Describe the p-value histogram:** Across all five batch-adjusted contrasts (`pvalue_histogram_*.png`), the histograms show the expected well-calibrated anti-conservative shape: a sharp spike near `p = 0` (reflecting true differential expression) smoothly transitioning into a flat, roughly uniform tail from `p ≈ 0.3` to `1.0`. There is no U-shape, no hill near 0.5, and no spike at 1.0, which confirms that the Step 2 low-count filter (`≥ 10` counts in `≥ 5` samples) prevented discrete zero-count artefacts and that the Wald test variance estimates are not visibly miscalibrated. Even `G1_vs_Control` and `G2_vs_Control` show a clear spike near 0 (larger in G1 than G2 because G1 has `n = 10` vs. `n = 5` and includes the two strong ECM/inflammation outliers `01-0037` and `32-0016`).

- **Run the analysis with and without batch in the design (`results/step3_de/design_comparison.csv`):**

| Contrast | `~ <factor>` (no batch) | `~ batch + <factor>` (with batch) | Significant in both | No-batch only | With-batch only | LFC Spearman |
|----------|-------------------------|-----------------------------------|---------------------|---------------|-----------------|--------------|
| `FSHD_vs_Control` | 6,762 | 3,602 | 3,553 | 3,209 | 49 | 0.9739 |
| `G1_vs_Control` | 3,168 | 771 | 757 | 2,411 | 14 | 0.9621 |
| `G2_vs_Control` | 370 | 207 | 179 | 191 | 28 | 0.9559 |
| `G3_vs_Control` | 3,877 | 1,899 | 1,870 | 2,007 | 29 | 0.9778 |
| `G4_vs_Control` | 9,953 | 6,241 | 6,049 | 3,904 | 192 | 0.9629 |

Adding `batch` cuts significant gene counts by 47% in `FSHD_vs_Control` and by **76%** in `G1_vs_Control` (removing 2,411 genes that were only significant without batch), while >96% of batch-adjusted calls in every large contrast are also significant without batch and genome-wide log2 fold-change rankings remain highly consistent (`Spearman r = 0.956–0.978`).

- **Group 1 vs Control (`G1_vs_Control`) despite near-zero DUX4 biomarker expression:**
  In my batch-adjusted analysis, **771 genes** (`723` up, `48` down; `3,168` without batch adjustment) are differentially expressed at `padj < 0.05` between Group 1 (`n = 10`) and Controls (`n = 9`), with top hits including `COMP`, `PRG4`, `TNMD`, `PLA2G2A`, `TNC`, `CTGF`, `ADAM12`, and `CDKN1A`. Beyond true early/sub-threshold FSHD pathology (as Wang et al. hypothesize), several **non-disease explanations** can drive these 771 genes:
  1. **Anatomical muscle-type mismatch:** All 9 controls are quadriceps biopsies, whereas 9 of the 10 Group 1 FSHD biopsies are from other lower-leg muscles (5 tibialis anterior, 4 gastrocnemius, only 1 quadriceps; Wang et al. Results p. 478). Fast/slow fiber-type composition, tendon/connective-tissue proportion (note `COMP`, `TNMD`, `PRG4`, `TNC`), and baseline ECM expression differ substantially across human lower-limb muscles.
  2. **Age and sex confounding:** FSHD subjects are ~19 years older on average (mean 54 vs. 35 yr) and mostly male (65% male vs. 33% male in controls), both known drivers of skeletal muscle transcriptional differences (including senescence/cell-cycle genes such as `CDKN1A` and baseline fibrotic/ECM turnover).
  3. **Outlier and tissue-composition leverage:** Two Group 1 biopsies (`01-0037` and `32-0016`) are major PCA outliers (`results/step2_qc/pca_by_rnaseq_rank.png`); `32-0016` has high MRI fatty replacement (`fat.fraction = 0.43`, `t1 = 3`, `stir = 2`), so adipocyte and fibrous tissue infiltration inflates Group 1 mean expression of ECM, lipid, and immune genes.
  4. **Residual batch and collection-site effects:** Two Group 1 samples sit in Batch II (which has zero controls), and controls were banked solely at Rochester using UCH-modified Bergstrom needles whereas FSHD biopsies span Seattle and Rochester.
  5. **Double-dipping note on Groups 2–4 (not G1 specifically, but part of the same grouping design):** Because Groups 1–4 (`char:rnaseq.rank`) were defined by hierarchical clustering on the four DUX4 biomarkers (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`), testing DUX4 target genes between Groups 3–4 and Controls on the same dataset is **circular (double-dipping)**: p-values and fold changes for DUX4 targets are inflated by selection on the outcome and cannot be treated as independent statistical validation.

## Decisions I made

- Set `ADJUST_FOR_BATCH = True` (`~ batch + condition` and `~ batch + group`) as the primary design in `scripts/step3_differential_expression.py`, because batch is strongly imbalanced across conditions/groups and coupled to library depth; also kept an automated sensitivity comparison against `~ <factor>` written to `results/step3_de/design_comparison.csv` so both designs are transparent and reproducible.
- Kept PyDESeq2's default Wald test, independent filtering, and Cook's outlier handling at `alpha = 0.05` without an extra arbitrary post-hoc LFC threshold in the DE tables, since Wang et al. do not state their exact DESeq2 LFC/padj cutoffs in the paper.
- Flagged the circularity (double-dipping) of testing DUX4 targets across groups that were defined from DUX4 target expression on the same 43 samples.
