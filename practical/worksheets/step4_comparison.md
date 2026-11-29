# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

- **How the paper computes the score, with the sentence relied on:**
  In Materials and Methods (*RNA-Seq analysis*, Wang et al. 2019, PMC6337697): *"Using DESeq2's regularized log2 scaling [30] on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4. Group 1 exhibited the lowest expression, whereas group 4 the highest. The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."*
  In formula terms, for the four biomarkers (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`), each biopsy's score is the sum across the four genes of `transformed(sample) - mean(transformed(controls))`.
- **What I could not apply as stated, and the substitute I chose:**
  PyDESeq2 does not implement R DESeq2's regularized log2 (`rlog`) transformation. As a transparent Python substitute in `scripts/step4_compare_with_paper.py` (`biomarker_score()`), I computed **DESeq2 median-of-ratios size factors** across all 27,506 raw count genes (`_deseq2_size_factors()`), normalized the four biomarker counts by those size factors, applied **`log2(normalized_count + 1)`**, subtracted the mean of the 9 controls per gene, and summed across the 4 genes. Because `log2(norm + 1)` lacks `rlog`'s empirical-Bayes shrinkage toward the prior mean for low-count genes, its absolute scale is roughly ~2× larger than GEO's deposited `rnaseq.score`, while preserving the rank order nearly identically (`Spearman r = 0.9953`).

| Item | Paper or GEO | Me (`results/step4_comparison/`) | Agree? |
|------|--------------|----------------------------------|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6 (total 34 FSHD + 9 Controls = 43) | 10, 5, 13, 6; my score separates all 4 groups with **0 overlap** (G1: -0.51–1.67, G2: 2.58–5.23, G3: 10.00–21.43, G4: 24.63–32.28) | Yes (exact counts and 100% boundary separation) |
| My score against the deposited score (Spearman) | Reference (`char:rnaseq.score`, n = 34 FSHD) | **r = 0.9953** (`p = 5.75e-34`, `score_mine_vs_deposited.png`) | Yes (ranks virtually identical; ~2× unshrunk scale) |
| Biomarker expression in the controls | Zero reads for most biomarkers; all < 0.1 RPKM | Raw counts `<= 3` across all 9 controls (`PRAMEF2` max 0, `LEUTX` max 1, `KHDC1L` max 2, `TRIM43` max 3); my score median `-0.51` (range `-0.51` to `1.90`) | Yes |
| STIR-positive biopsies that express DUX4 targets | 20/23 (87%; 91% if fat-rich outlier `32-0016` excluded) | **20/23 (87.0%)** STIR+ biopsies belong to groups 2–4 (same 3 STIR+ biopsies in group 1, including `32-0016`) | Yes (exact match) |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: `1.4 (SD 2.4)` vs STIR+: `7.7 (SD 5.7)`, `P < 0.001` (Fig. 2) | My score: MRI-normal (n=10) **`2.86 (SD 5.75)`** vs STIR+ (n=23) **`15.41 (SD 9.81)`** (Mann–Whitney `p = 7.47e-4`, Welch t `p = 8.71e-5`); GEO deposited score gives `1.38 (SD 2.58)` vs `7.67 (SD 5.85)` | Yes in direction & significance (~2× absolute scale from unshrunk log2 vs rlog) |
| Score against STIR rating (Spearman) | `rs = 0.61, P < 0.001` (n = 34) | **`rs = 0.573`** (`p = 3.97e-4`, Bonferroni across 7 vars `p = 2.78e-3`) | Yes (close magnitude & significance) |
| Score against pathology score (Spearman) | `rs = 0.63, P < 0.001` (n = 32) | **`rs = 0.574`** (`p = 6.00e-4`, Bonferroni across 7 vars `p = 4.20e-3`) | Yes (close magnitude & significance) |

- **Multiple-testing correction on correlations:**
  The main Results text reports **12 Spearman rank correlations with p-values** (1 T1–DIXON, 4 MRI–pathology, 1 pathology–RNA, and 6 MRI–RNA score/rank; plus a full correlation matrix in Supplementary Fig. S7). **The authors did not correct for multiple testing** (no Bonferroni, Benjamini–Hochberg, or FDR adjustment is mentioned anywhere in the paper; all reported p-values are raw). Under Bonferroni adjustment across the 7 non-score variables in `results/step4_comparison/score_correlations.csv`, the strong associations (`STIR`, `active`, `inflam`, `path.score`, `rnaseq.rank`) remain significant (`p_bonf <= 0.0042`), whereas weaker ones like `T1` (`p = 0.020 → p_bonf = 0.139`) and `fat.fraction` (`p = 0.170 → p_bonf = 1.0`) do not.

## Differential expression

The paper compares each FSHD group (Groups 1–4, plus the two Group 1 outliers `01-0037` and `32-0016`) against the 9 controls using R/3.4, Bioconductor 3.5, DESeq2, and GOSeq, without documenting low-count filtering thresholds, exact DESeq2 version, or whether `batch` was included in the design. My analysis uses PyDESeq2 `0.5.4` on all 43 biopsies (retaining `01-0022-1`) and 20,455 genes (`>= 10` counts in `>= 5` samples) with batch-adjusted designs `~ batch + condition` and `~ batch + group` (and compares against `~ condition` and `~ group` in `results/step3_de/design_comparison.csv`).

| Item | Paper | Me (`results/step3_de/`, `results/step4_comparison/`) | Agree? |
|------|-------|-------------------------------------------------------|--------|
| Samples used | 34 FSHD + 9 Control = 43 (confirmed in Fig. 3, which includes `01-0022-1`) | 34 FSHD + 9 Control = 43 (after fixing Step 2 join key to GEO `title`) | Yes |
| Filtering | Undocumented in paper/GEO (deposited count file already pre-filtered to 27,506 of 60,554 GENCODE v24 genes) | `>= 10` raw counts in `>= 5` samples → 20,455 genes kept (all 4 biomarkers retained) | Partly (had to decide) |
| DE method and version | R 3.4 / Bioconductor 3.5 `DESeq2` (exact package version unstated) | Python `PyDESeq2 0.5.4` (`alpha = 0.05`) | Equivalent framework, different implementation |
| Design and covariates | Unstated in Methods (likely `~ group`, no batch/age/sex/muscle covariate mentioned) | Primary `~ batch + condition` & `~ batch + group`, compared against `~ condition` & `~ group` (`design_comparison.csv`) | Differ by design choice (justified batch adjustment) |
| DUX4 target genes that differ in group 3 | 47/54 DUX4 candidate genes differentially expressed (Results) | All 4 core biomarkers strongly upregulated (`LEUTX` +4.72, `KHDC1L` +6.27, `PRAMEF2` +7.16, `TRIM43` +5.94; `padj` `5.5e-10` to `6.1e-4`), plus `ZSCAN4`, `MBD3L2`, `RFPL2` strongly up | Yes (with circularity caveat) |
| DUX4 target genes that differ in group 4 | 54/54 DUX4 candidate genes differentially expressed (Results) | All 4 core biomarkers massively upregulated (`LEUTX` +8.04, `KHDC1L` +8.49, `PRAMEF2` +9.52, `TRIM43` +8.76; `padj` `4.9e-16` to `3.1e-10`); top 10 of `de_G4_vs_Control.csv` dominated by DUX4 targets (`CCNA1`, `PRAMEF6/25/26/5/15`, `KHDC1L`, `ZSCAN4`, `SLC34A2`) | Yes (with circularity caveat) |
| Other genes the paper highlights, and their direction (`paper_claims.csv`) | 9 Fig. 4 immune/complement genes (`C1QA`, `C1QB`, `C2`, `C3`, `C7`, `CCL18`, `CD44`, `CTLA4`, `TIMP1`) + 9 Fig. 5 ECM/inflammation/fat genes (`CDKN1A`, `CIDEC`, `COL1A1`, `COL1A2`, `COL3A1`, `COMP`, `PLA2G2A`, `SAA1`, `SFRP2`) all **up**; `MYF5` & `MYOD1` **down** in G1 outliers | **FSHD vs Control & G4 vs Control:** **22/22 (100%)** match direction and **22/22 (100%)** have `padj < 0.05`. **G3 vs Control:** 22/22 direction, 19/22 significant (`C7`, `COL1A2`, `COL3A1` trending `padj = 0.061–0.084`). **G1 vs Control:** 13/18 Fig. 4–5 genes already significant (`padj < 0.05`), 0/4 DUX4 biomarkers significant; `MYF5` (-0.43, `padj = 0.60`) & `MYOD1` (+0.06, `padj = 0.96`) are **not** significant across all 10 G1 biopsies (paper tested the 2 G1 outliers only) | Strong agreement on Figs. 1, 4, 5; nuanced difference on `MYF5`/`MYOD1` subset |

## What is missing to reproduce the paper

- **Stated in the paper but not matching the deposited data:**
  - The paper prints `"deposited to GEO series GSExxxxx"` instead of `GSE115650`.
  - GEO's `char:sample_id` (`01-0022`) disagrees with the counts CSV header and GEO `title` (`01-0022-1`) on `GSM3186680`.
  - The paper describes control demographics (6F/3M, mean age 35, range 19–56) and specific muscles biopsied (9 quadriceps controls vs 6 quadriceps, 14 gastrocnemius, 13 tibialis anterior, 1 hamstring in FSHD), none of which appear per sample in GEO (`char:age`/`char:gender` 0/9 in Controls; `char:tissue` = generic `muscle biopsy`).
  - Figs. 4–5 plot `log10(RPKM)` and Fig. 1 uses `rlog`, whereas GEO deposits raw counts, `FPKM`, and `biosy_normalized_genecounts.csv.gz` (filename typo).
- **Not stated anywhere, decided by me:**
  - Low-count gene filtering threshold (`>= 10` counts in `>= 5` samples; 20,455 genes kept; note raw GEO counts were already pre-filtered from 60,554 to 27,506 genes without explanation).
  - PCA feature count (`n_top = 2000`, verified stable from 500 to 20,455 in `pca_ntop_sensitivity.csv`) and transformation (`log2(CPM + 1)`).
  - DE design formula (`~ batch + condition` and `~ batch + group`, compared quantitatively against `~ condition` and `~ group` in `design_comparison.csv`).
  - Exact hierarchical clustering distance/linkage and cutoffs used to partition Groups 1–4.
  - Multiple-testing adjustment for correlation analyses (Bonferroni across 7 tested GEO variables in `score_correlations.csv`).
- **Stated and matching, but I could not apply it:**
  - **DESeq2 `rlog` transformation:** Explicitly named in Methods for the biomarker score, but absent from PyDESeq2; substituted with DESeq2 size-factor normalized `log2(x + 1)` (`Spearman r = 0.9953` vs GEO's deposited score).
  - **R `DESeq2` (Bioconductor 3.5) & `GOSeq`:** Re-implemented differential expression in Python (`PyDESeq2 0.5.4`) per the practical workflow; `biopsy.dds.rda.gz` requires R.

## What the design allows the paper to claim

Differences between FSHD biopsies (n = 34) and Control biopsies (n = 9) **other than FSHD**, and whether GEO lets us adjust for them:

- **Sequencing batch (`char:batch`):** Unbalanced (Batches I & II have 0 controls; Batch III has ~2.5× higher library depth than Batch IV). **Partly adjustable** via `~ batch + <factor>`, though within-batch contrasts rely only on Batches III and IV (reducing power for G4 where 4/6 samples are in Batch I).
- **Anatomical muscle sampled:** All 9 controls are **quadriceps**, whereas 28/34 FSHD biopsies are non-quadriceps (14 gastrocnemius, 13 tibialis anterior, 1 hamstring). **Not adjustable** from GEO (`char:tissue` is `muscle biopsy` for all 43 samples).
- **Age:** Controls are ~19 years younger on average (mean 35, range 19–56) than FSHD (mean 54, range 20–75). **Not adjustable** from GEO (`char:age` missing for 9/9 controls).
- **Sex:** Controls are 67% female (6F/3M) vs 35% female in FSHD (12F/22M). **Not adjustable** from GEO (`char:gender` missing for 9/9 controls).
- **Recruiting site & needle type:** All 9 controls came from Rochester (UCH-modified Bergstrom needle), whereas FSHD came from both Rochester and Seattle (regular Bergstrom needle). **Not adjustable** from GEO (site not recorded).
- **Kinship & selection bias:** Controls are unaffected relatives/spouses of FSHD patients, while FSHD biopsies preferentially targeted STIR+ muscles when safely accessible. **Not adjustable** from GEO.

**Evaluation of one paper conclusion:**
- **Conclusion:** *"Elevated MRI STIR signal has substantial predictive value for identifying FSHD muscles with DUX4 target gene expression (20/23 = 87%) and active pathology, whereas early ECM/complement gene elevation distinguishes Group 1 FSHD muscles from controls."*
- **How far my analysis supports it:**
  - The **within-FSHD MRI–biomarker link is strongly supported**: our recomputed score reproduces the deposited score (`r = 0.9953`), confirms 20/23 (87%) STIR+ muscles express DUX4 targets (Groups 2–4), and confirms large, Bonferroni-significant correlations with STIR (`r = 0.573, p_bonf = 2.78e-3`), active pathology (`r = 0.692, p_bonf = 8.14e-5`), and total pathology (`r = 0.574, p_bonf = 4.20e-3`). Because these correlations are **within the 34 FSHD patients**, they are unaffected by the control-group mismatches!
  - By contrast, the **Group 1 vs Control DE claim** (and unstratified FSHD vs Control ECM/immune DE) is only **partially supported**: while 13/18 Fig. 4–5 genes are indeed upregulated in `G1_vs_Control` even after batch adjustment (and all 22/22 Fig. 1/4/5 genes in `FSHD_vs_Control`), **unadjustable confounding by muscle type (quadriceps controls vs gastrocnemius/TA FSHD), age (~19-year gap), and sex** means we cannot rule out that part of the Group 1 signal reflects muscle-site or age differences (e.g., tendon/ECM genes `TNMD`, `COMP`, `PRG4` topping `G1_vs_Control`) rather than early FSHD pathology alone.

## What I would ask the authors

1. Can you deposit per-sample **muscle biopsied**, **control age**, **control sex**, **study site**, and **FSHD1/FSHD2 status** in GEO `GSE115650` (and issue an erratum replacing `GSExxxxx` in the paper), so readers can test whether Group 1 ECM/immune differences persist after adjusting for muscle type and age?
2. What exact **pre-filtering rule** reduced the 60,554 GENCODE v24 genes to the 27,506 rows in `GSE115650_biopsy_genecounts.csv.gz`, and did your DESeq2 differential expression models adjust for `batch`?
3. Why were `01-0037` and `32-0016` highlighted as Group 1 outliers without reporting a sensitivity analysis of `G1_vs_Control` with and without those two biopsies (and restricted to the 6 quadriceps FSHD biopsies vs the 9 quadriceps controls)?

## Choices I made and would defend

- **Retained `01-0022-1` (`GSM3186680`) by joining on GEO `title`** (confirmed present in the paper's Figure 3) rather than silently dropping it via `char:sample_id`.
- **Used DESeq2 median-of-ratios size-factor `log2(x + 1)` for `biomarker_score()`** as the closest principled Python substitute for R `rlog`, achieving `Spearman r = 0.9953` and 100% separation of Groups 1–4 while transparently explaining the ~2× scale factor.
- **Kept `~ batch + <factor>` as primary DE design** and automated the `~ <factor>` vs `~ batch + <factor>` comparison (`design_comparison.csv`) to expose batch sensitivity openly rather than hiding it.
- **Coded a quantitative reproducibility scorecard** (`results/step4_comparison/reproducibility_metrics.csv`, Part C of `scripts/step4_compare_with_paper.py`) measuring GEO metadata completeness (`0.286` Controls vs `0.987` FSHD), biomarker concordance (`r = 0.9953`, boundary separation `1.000`), batch-design Jaccard stability (`0.238–0.596`), and paper-claim replication (`22/22` in `FSHD_vs_Control` and `G4_vs_Control`) to directly support Part 2 of the report.
