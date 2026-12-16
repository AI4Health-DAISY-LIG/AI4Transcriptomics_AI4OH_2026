# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

- **Input matrix (which file, which filter):** `data/processed/counts_filtered.csv` and `data/processed/metadata.csv` from Step 2 — all **43 samples** (joined on GEO `title`, retaining `01-0022-1`) and **20,455 genes** surviving `>= 10` raw counts in `>= 5` samples.
- **Design formula (primary):**
  - Condition model: `~ batch + condition`
  - Group model: `~ batch + group` (where `group` is `Control` or `G1`–`G4` from `char:rnaseq.rank`)
  - Reference level: `Control`; FDR threshold `alpha = 0.05`; PyDESeq2 `0.5.4`.
- **Covariates included and why:**
  - `batch` (`char:batch`, levels I–IV) is included because Step 1 (`results/step1_audit/crosstab_batch.csv`) and Step 2 (`results/step2_qc/library_sizes.png`) showed severe technical confounding: Batches I and II have **0 controls** (Batch I = 4 G4 + 1 G3; Batch II = 2 G1 + 1 G2 + 2 G3), while Controls appear only in Batches III (6) and IV (3), and Batch III has ~2.5× deeper libraries (median 71.8M) than Batch IV (28.0M). Including `batch` cuts likely batch-driven false positives sharply (e.g., `FSHD_vs_Control` drops from 6,763 to 3,602 DE genes; `G1_vs_Control` drops 4.1× from 3,166 to 771) while preserving 95–99% of batch-adjusted calls inside the unadjusted set, preserving fold-change ranking (`Spearman r = 0.96–0.98`), and keeping all 4 DUX4 biomarkers strongly significant in `FSHD`, `G3`, and `G4`.
  - **Trade-off acknowledged:** Because Batches I and II lack controls, `~ batch + <factor>` estimates disease contrasts mainly from within-batch comparisons in Batches III and IV (reducing within-batch G4 comparisons from 6 to 2), slightly reducing power and adding Cook's-distance `NaN`s (43–88 genes, <0.4%). I judge controlling a confirmed technical confounder preferable to accepting ~2,400–3,900 extra unadjusted calls.
- **Covariates you wanted and could not include, and why:**
  - `char:age` and `char:gender`: **100% missing (0/9)** for Controls in GEO (`results/step1_audit/missing_values.csv`), even though the paper shows major imbalances (Control mean age 35 vs FSHD 54; Control 67% female vs FSHD 35% female).
  - **Specific muscle biopsied** (quadriceps vs tibialis anterior vs gastrocnemius vs hamstring): **not recorded per sample in GEO** (`char:tissue = muscle biopsy` for all 43), even though all 9 controls are quadriceps while 28/34 FSHD biopsies are non-quadriceps muscles.
  - **Study site / needle type** (Seattle vs Rochester) and **FSHD1 vs FSHD2 genotype**: not recorded as metadata columns in GEO.
- **Number of samples per group:**
  - Condition model: `Control = 9`, `FSHD = 34` (total 43).
  - Group model: `Control = 9`, `G1 = 10`, `G2 = 5`, `G3 = 13`, `G4 = 6` (total 43).
  - Batch × group breakdown: Batch I (`G3=1, G4=4`), Batch II (`G1=2, G2=1, G3=2`), Batch III (`Control=6, G1=4, G2=4, G3=6, G4=2`), Batch IV (`Control=3, G1=4, G3=4`).

## Results

Primary design (`~ batch + condition` and `~ batch + group`, from `results/step3_de/summary.txt`):

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 20,455 | 3,602 | 2,895 | 707 |
| Group 1 vs Control | 20,455 | 771 | 723 | 48 |
| Group 2 vs Control | 20,455 | 207 | 192 | 15 |
| Group 3 vs Control | 20,455 | 1,899 | 1,529 | 370 |
| Group 4 vs Control | 20,455 | 6,240 | 3,822 | 2,418 |

**Figures (in `results/step3_de/`):**
- MA plots: `ma_FSHD_vs_Control.png`, `ma_G1_vs_Control.png`, `ma_G2_vs_Control.png`, `ma_G3_vs_Control.png`, `ma_G4_vs_Control.png`
- Volcano plots: `volcano_FSHD_vs_Control.png`, `volcano_G1_vs_Control.png`, `volcano_G2_vs_Control.png`, `volcano_G3_vs_Control.png`, `volcano_G4_vs_Control.png`
- P-value histograms: `pvalue_histogram_FSHD_vs_Control.png`, `pvalue_histogram_G1_vs_Control.png`, `pvalue_histogram_G2_vs_Control.png`, `pvalue_histogram_G3_vs_Control.png`, `pvalue_histogram_G4_vs_Control.png`

**Top 10 genes by adjusted p-value for `FSHD_vs_Control` (`results/step3_de/de_FSHD_vs_Control.csv`, `~ batch + condition`):**

| Rank | Gene ID | Symbol | baseMean | log2FoldChange | padj |
|------|---------|--------|----------|----------------|------|
| 1 | `ENSG00000105664.10` | `COMP` | 1057.2 | +7.70 | 1.58e-11 |
| 2 | `ENSG00000124762.13` | `CDKN1A` | 1187.9 | +3.27 | 3.22e-09 |
| 3 | `ENSG00000188257.10` | `PLA2G2A` | 1358.8 | +5.97 | 9.83e-08 |
| 4 | `ENSG00000116690.12` | `PRG4` | 1298.7 | +4.67 | 9.83e-08 |
| 5 | `ENSG00000041982.15` | `TNC` | 1829.6 | +3.35 | 1.21e-07 |
| 6 | `ENSG00000000005.5` | `TNMD` | 195.9 | +5.11 | 1.58e-07 |
| 7 | `ENSG00000082397.16` | `EPB41L3` | 770.3 | +1.64 | 3.68e-07 |
| 8 | `ENSG00000198336.9` | `MYL4` | 342.5 | +3.92 | 2.61e-06 |
| 9 | `ENSG00000123610.4` | `TNFAIP6` | 70.2 | +1.75 | 2.72e-06 |
| 10 | `ENSG00000118523.5` | `CTGF` | 2490.2 | +2.11 | 2.72e-06 |

*(For comparison, `G4_vs_Control` top 10 in `de_G4_vs_Control.csv` is dominated by DUX4 target genes: `CCNA1` [+8.39, `7.87e-17`], `PRAMEF6` [+10.28, `3.65e-16`], `KHDC1L` [+8.49, `4.89e-16`], `PRAMEF25` [+10.56], `PRAMEF26` [+10.56], `ZSCAN4` [+7.25], `PRAMEF5` [+10.76], `PRAMEF15` [+10.30], `MYL4` [+6.90], `SLC34A2` [+9.60].)*

## Checks

- **P-value histograms:** All five contrasts (`pvalue_histogram_*.png`) show the classic well-calibrated anti-conservative distribution: a flat, uniform null tail across `p = 0.2–1.0` with a sharp spike near `p = 0` (strongest in `G4_vs_Control` and `FSHD_vs_Control`, smallest in `G2_vs_Control`), indicating appropriate dispersion modeling and no obvious p-value inflation or conservative misspecification.
- **Comparison with vs without batch (`results/step3_de/design_comparison.csv` and `design_comparison_genes.csv`):**

| Contrast | `~ factor` (no batch) | `~ batch + factor` (with batch) | Significant in both | Only without batch | Only with batch | Jaccard | LFC Spearman |
|----------|----------------------:|--------------------------------:|--------------------:|-------------------:|----------------:|--------:|-------------:|
| `FSHD_vs_Control` | 6,763 | 3,602 | 3,553 | 3,210 | 49 | 0.522 | 0.974 |
| `G1_vs_Control` | 3,166 | 771 | 757 | 2,409 | 14 | 0.238 | 0.962 |
| `G2_vs_Control` | 371 | 207 | 179 | 192 | 28 | 0.449 | 0.956 |
| `G3_vs_Control` | 3,878 | 1,899 | 1,870 | 2,008 | 29 | 0.479 | 0.978 |
| `G4_vs_Control` | 9,951 | 6,240 | 6,049 | 3,902 | 191 | 0.596 | 0.963 |

  - **Genes disappearing after batch adjustment (`design_comparison_genes.csv`):** 3,210 genes in `FSHD_vs_Control` lose significance, for two distinct reasons: (i) reduced effect size when batch differences are controlled (e.g., `AHRR` l2FC `2.38 → 0.50`, `padj 4.65e-4 → 0.606`; `ANKRD1` l2FC `2.70 → 1.63`, `padj 2.21e-4 → 0.107`), and (ii) Cook's-distance outlier filtering / reduced within-batch power (e.g., `FOSL1`, `EGR3`, `HBD` become `padj = NaN`; `PRAMEF7` moves from `padj = 0.0013` to `0.0544`).
  - **Genes appearing after batch adjustment:** Only 49 genes in `FSHD_vs_Control` gain significance as removing batch variance sharpens within-batch contrasts (e.g., `PM20D1` l2FC `-0.75 → -1.56`, `padj 0.257 → 0.0076`; `CRYM` l2FC `-0.80 → -3.10`, `padj 0.356 → 0.013`; `CSF3R` `padj 0.100 → 0.025`).
  - **Biomarkers remain robust:** Under `~ batch + factor`, all four biomarkers (`PRAMEF2`, `TRIM43`, `KHDC1L`, `LEUTX`) remain strongly upregulated and significant in `FSHD_vs_Control` (`padj` `3.6e-4` to `1.9e-2`), `G3_vs_Control` (`5.5e-10` to `6.1e-4`), and `G4_vs_Control` (`4.9e-16` to `3.1e-10`), and non-significant in `G1_vs_Control` (`padj >= 0.74`).

- **Circularity ("double dipping") in `G1`–`G4` vs Control:**
  - The authors constructed Groups 1–4 (`char:rnaseq.rank`) directly by clustering/ranking the 34 FSHD biopsies on the expression of DUX4 target genes (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`). Testing differential expression of DUX4 target genes between those data-defined groups (`G3`, `G4`) and Controls uses the **same data both to select/partition the samples and to compute p-values** ("double dipping" / selection bias). Consequently, p-values and fold changes for DUX4 targets in `G3_vs_Control` and `G4_vs_Control` are artificially inflated (while artificially attenuated in `G1_vs_Control`), so they cannot be treated as independent statistical validation of DUX4 target upregulation. Only the unstratified `FSHD_vs_Control` contrast (which does not condition on the biomarker score) provides an unbiased test of DUX4 target elevation.

- **Why Group 1 still shows 771 DE genes (`723 up, 48 down`) vs Controls despite near-zero biomarker expression:**
  - **Non-disease / confounding explanations (cannot be removed with GEO metadata):**
    1. **Anatomical muscle-type confounding:** All 9 controls are **quadriceps**, whereas the 10 Group 1 FSHD biopsies are **1 quadriceps, 4 gastrocnemius, and 5 tibialis anterior** (Wang et al., Results). Normal transcriptional differences between distal calf/shin muscles and quadriceps—including connective-tissue/myotendinous genes like `TNMD` (+5.09), `COMP` (+7.37), and `PRG4` (+4.89), which sit at the very top of `de_G1_vs_Control.csv`—can drive substantial DE unrelated to FSHD.
    2. **Age confounding:** Controls are ~19 years younger on average (mean 35, range 19–56) than FSHD subjects (mean 54, range 20–75); aging alters skeletal muscle ECM, fibrosis, and inflammation.
    3. **Sex imbalance:** Controls are 67% female (6F/3M) vs 35% female in FSHD (12F/22M).
    4. **Study site / biopsy needle differences:** All 9 controls were banked at Rochester (UCH-modified Bergstrom needle), whereas FSHD biopsies came from both Rochester and Seattle (regular Bergstrom needle).
    5. **Leverage from Group 1 outliers:** Biopsy `32-0016` (Batch IV, 43% MRI fat fraction, strong adipocyte/ECM/immune signature) and `01-0037` (Batch II) strongly shift Group 1 expression away from controls.
  - *(Biological disease explanation also proposed by the paper: rare, transient, or sub-detection bursts of DUX4 in a few myonuclei may leave cumulative secondary ECM/fibrosis and early complement/immune signatures—e.g. `COL1A1`, `FN1`, `TNC`, `CTGF`—even when DUX4 target mRNA is undetectable at biopsy.)*

## Decisions I made

- **Primary design:** Set `ADJUST_FOR_BATCH = True` (`~ batch + condition` and `~ batch + group`) in `scripts/step3_differential_expression.py` to control the severe batch imbalance (`char:batch`), while documenting the within-batch power trade-off caused by Batches I & II lacking controls.
- **Automated sensitivity audit:** Extended `scripts/step3_differential_expression.py` to fit both designs and output `results/step3_de/design_comparison.csv` and `results/step3_de/design_comparison_genes.csv` automatically so the design comparison is 100% reproducible from a fresh clone.
- **Unbiased vs stratified interpretation:** Use `FSHD_vs_Control` as the non-circular primary test of disease-wide differential expression, and treat `G1`–`G4_vs_Control` as exploratory/descriptive comparisons to the paper's Tables S4–S10 while flagging circularity for DUX4 targets and unadjustable muscle/age/sex confounding for Group 1.
