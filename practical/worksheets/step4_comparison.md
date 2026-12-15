# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on:
Using DESeq2's regularized log2 transformation (`rlog`) on the four DUX4 candidate biomarkers (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`), each biopsy's FSHD score is computed as the sum across those four genes of each gene's `rlog` expression minus the mean `rlog` expression of the nine control biopsies. Verbatim sentence (Wang et al. 2019, Materials and Methods, *RNA-Seq analysis*, p. 484):
> *"Using DESeq2's regularized log2 scaling [30] on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4. Group 1 exhibited the lowest expression, whereas group 4 the highest. The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."*

What you could not apply as stated, and the substitute you chose:
PyDESeq2 (v0.5.4) does not implement DESeq2's `rlog` transformation. I substituted PyDESeq2's **Variance Stabilizing Transformation (VST)** (`dds.vst_fit()` + `dds.vst_transform()`, fit with an intercept-only blind design `~ 1` on all genes with non-zero counts), then extracted the four biomarkers, subtracted each biomarker's mean VST value across the 9 controls, and summed the four differences per sample (`scripts/step4_compare_with_paper.py:biomarker_score`). VST is DESeq2's own variance-stabilized log2-scale sibling to `rlog`, and it reproduces the deposited `char:rnaseq.score` ranking almost identically (`Spearman r = 0.996`, `n = 34`; zero overlap between authors' groups 1–4 in `results/step4_comparison/score_mine_vs_deposited.png`).

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | Paper & GEO: G1 = 10, G2 = 5, G3 = 13, G4 = 6 (total 34 FSHD + 9 Controls = 43) | Same counts when joining on GEO `title` (43/43 samples, rescuing `01-0022-1` in G3). My VST score separates the 4 groups with zero overlap: Ctrl `[-0.32, 1.19]`, G1 `[-0.32, 1.08]`, G2 `[1.40, 3.23]`, G3 `[5.82, 13.82]`, G4 `[16.51, 23.73]` (`results/step4_comparison/summary.txt`). | Yes (exact sample counts and monotonic group separation) |
| My score against the deposited score (Spearman) | GEO `char:rnaseq.score` (n = 34 FSHD; NA for controls) | `Spearman r = 0.996` (`n = 34`, `results/step4_comparison/score_correlations.csv`, `score_mine_vs_deposited.png`) | Yes (near-identical rank order; VST has slightly wider scale than `rlog`: max 23.73 vs. 21.23) |
| Biomarker expression in the controls | Paper: zero reads for most biomarkers, a few reads `< 0.1 RPKM` | Raw counts in 9 controls: `PRAMEF2` = 0 in 9/9; `LEUTX` = 0 in 8/9 (max 1 read); `TRIM43` = 0 in 8/9 (max 3 reads); `KHDC1L` = 0 in 7/9 (max 2 reads). My VST control score: median `-0.32`, range `[-0.32, 1.19]`. | Yes |
| STIR-positive biopsies that express DUX4 targets | Paper: `20/23 (87%)` in groups 2–4 (`91%` if excluding adipocyte-rich `32-0016`) | `20/23 (87.0%)` STIR+ biopsies (`char:stir > 0`) fall in groups 2–4, and identically `20/23 (87.0%)` exceed the maximum control VST score (`1.19`) (`results/step4_comparison/summary.txt`). | Yes (exact match) |
| Mean score in MRI-normal and in STIR-positive muscles | Paper (Fig. 2): MRI-normal `1.4 (SD 2.4)` vs. STIR+ `7.7 (SD 5.7)`, `P < 0.001`. On GEO deposited `rnaseq.score`: MRI-normal (`n = 10`) `1.38 (SD 2.58)` vs. STIR+ (`n = 23`) `7.67 (SD 5.85)` | My VST score: MRI-normal (`stir == 0 & t1 == 0`, `n = 10`) `mean = 1.71 (SD 3.54)` vs. STIR+ (`stir > 0`, `n = 23`) `mean = 10.03 (SD 7.05)`; Mann-Whitney `p = 7.47e-4`, Welch t-test `p = 9.27e-5` (both `< 0.001`). | Qualitatively yes (`p < 0.001`); absolute means differ slightly due to VST vs. `rlog` scale, and paper SDs appear to use population SD (`ddof=0`) |
| Score against STIR rating (Spearman) | Paper: `r_s = 0.61 (P < 0.001)`; GEO deposited `rnaseq.score` vs. `char:stir`: `r_s = 0.555` (`n = 34`) | My VST score vs. `char:stir`: `r_s = 0.577` (`n = 34`, `results/step4_comparison/score_correlations.csv`) | Partially: same moderate-strong positive direction, but **neither** my VST score (`0.577`) nor the authors' own GEO `rnaseq.score` (`0.555`) reaches the paper's `0.61` |
| Score against pathology score (Spearman) | Paper: `r_s = 0.63 (P < 0.001)`; GEO deposited `rnaseq.score` vs. `char:path.score`: `r_s = 0.584` (`n = 32`) | My VST score vs. `char:path.score`: `r_s = 0.571` (`n = 32`, `results/step4_comparison/score_correlations.csv`) | Partially: same positive direction, but **both** my score (`0.571`) and GEO's deposited score (`0.584`) sit below the paper's `0.63` (same pattern for `t1`: `0.398`/`0.392` vs. paper `0.49`; `fat.fraction`: `0.241`/`0.226` vs. paper `0.34`) |

**Correlations reported and multiple-testing correction:**
The main text of Wang et al. (2019) reports **12 Spearman rank correlations with p-values**:
1. T1 rating vs. DIXON fat fraction (`r_s = 0.65, P < 0.001`)
2. T1 score vs. total pathology (`r_s = 0.61, P < 0.001`)
3. T1 fat fraction vs. total pathology (`r_s = 0.58, P = 0.001`)
4. DIXON fat fraction vs. pathology in T1 = 0 subgroup (`r_s = 0.35, P = 0.14`)
5. STIR score vs. total pathology (`r_s = 0.42, P = 0.017`)
6. Total pathology vs. RNA target expression (`r_s = 0.63, P < 0.001`)
7. T1 whole rating vs. RNA score (`r_s = 0.49, P = 0.005`)
8. T1 whole rating vs. RNA rank (`r_s = 0.47, P = 0.008`)
9. Fat fraction whole vs. RNA score (`r_s = 0.34, P = 0.06`)
10. Fat fraction whole vs. RNA rank (`r_s = 0.32, P = 0.08`)
11. STIR rating whole vs. RNA score (`r_s = 0.61, P < 0.001`)
12. STIR rating whole vs. RNA rank (`r_s = 0.63, P < 0.001`)
*(Plus an additional full pairwise correlation matrix summarized in Supplementary Fig. S7.)*
**No multiple-testing correction** (neither Bonferroni, Holm, nor FDR) is reported in Materials & Methods (*Biostatistical analysis*) or Results. At a Bonferroni threshold for just the 12 main-text correlations (`0.05 / 12 = 0.0042`), borderline associations such as `STIR vs. pathology (P = 0.017)`, `T1 whole rating vs. RNA score (P = 0.005)`, and `T1 whole rating vs. RNA rank (P = 0.008)` would no longer cross `0.05`.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software versions, which thresholds, which genes. Then the same items from your own `results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD biopsies (G1 = 10, G2 = 5, G3 = 13, G4 = 6) + 9 control quadriceps biopsies (43 total); also tested the 2 G1 outliers (`01-0037`, `32-0016`) separately vs. Controls (Table S4) | All 43 samples (9 Controls, 34 FSHD: G1 = 10, G2 = 5, G3 = 13, G4 = 6) after fixing Step 2's join key to GEO `title` so `GSM3186680` (`01-0022-1`) is not dropped (`results/step3_de/summary.txt`) | Yes (once the GEO `sample_id` mismatch bug is fixed) |
| Filtering | Not stated in Materials & Methods | Raw count ≥ 10 in ≥ 5 samples (smallest analyzed subgroup G2 = 5), keeping 20,455 / 27,506 genes and all 4 DUX4 biomarkers (`scripts/step2_qc_exploration.py`) | Cannot verify (missing from paper) |
| DE method and version | DESeq2 in R 3.4 / Bioconductor 3.5 (exact DESeq2 version not stated); GSEA via GOSeq | PyDESeq2 v0.5.4 on Python 3.12.16 (`uv.lock`), Wald test with Benjamini–Hochberg `padj < 0.05` | Different implementation (Python vs. R), same negative-binomial GLM framework |
| Design and covariates | Design formula not stated; no batch adjustment mentioned; no control age/sex/muscle-type covariates in GEO | Primary: `~ batch + condition` and `~ batch + group`; sensitivity comparison against `~ condition` and `~ group` in `results/step3_de/design_comparison.csv` | Paper silent; batch adjustment removes 47% of FSHD hits and 76% of G1 hits |
| DUX4 target genes that differ in group 3 | Paper claims `47/54` DUX4 candidate genes differentially expressed in Group 3 vs. Controls (Results p. 481); full 54-gene list is only in Supplementary Table S2, not on GEO | **4/4** core DUX4 biomarkers named in the main text (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`) are strongly up in `G3_vs_Control` (`LFC = +4.72 to +7.16`, `padj = 5.5e-10 to 6.1e-4`; `results/step4_comparison/claims_vs_results_G3_vs_Control.csv`). Canonical DUX4 targets (`CCNA1`, `PRAMEF6/25/26`, `ZSCAN4`) also dominate the top 10 of `de_G3_vs_Control.csv`. *(Note: testing DUX4 targets on groups defined by DUX4 biomarkers is circular.)* | Yes for the 4 main-text biomarkers; full 54-gene check requires Supplementary Table S2 |
| DUX4 target genes that differ in group 4 | Paper claims `54/54` DUX4 candidate genes differentially expressed in Group 4 vs. Controls (Results p. 481) | **4/4** core DUX4 biomarkers are massively up in `G4_vs_Control` (`LFC = +8.04 to +9.52`, `padj = 4.9e-16 to 3.1e-10`; `claims_vs_results_G4_vs_Control.csv`), and canonical DUX4 targets (`CCNA1`, `PRAMEF6/26/25/5/15`, `KHDC1L`, `ZSCAN4`, `SLC34A2`) fill 9 of the top 10 genes (`de_G4_vs_Control.csv`). *(Same double-dipping caveat.)* | Yes for the 4 main-text biomarkers; full 54-gene check requires Supplementary Table S2 |
| Other genes the paper highlights, and their direction | **Fig. 4** (9 immune/complement genes, up): `C1QA`, `C1QB`, `C2`, `C3`, `C7`, `CCL18`, `CD44`, `CTLA4`, `TIMP1`. **Fig. 5** (9 ECM/other genes, up): `CDKN1A`, `CIDEC`, `COL1A1`, `COL1A2`, `COL3A1`, `COMP`, `PLA2G2A`, `SAA1`, `SFRP2`. **Results (Table S4)** (2 myogenic regulators, down in G1 outliers): `MYF5`, `MYOD1` (`MyoD`). | In `FSHD_vs_Control` (`claims_vs_results_FSHD_vs_Control.csv`): **18/18** Fig. 4 & 5 immune/complement/ECM genes are significantly upregulated (`LFC = +1.45 to +7.70`, `padj = 1.6e-11 to 0.018`). In `G1_vs_Control`, `TIMP1`, `CDKN1A`, `COL1A1`, `SFRP2` are already significant (`padj < 0.034`) and `C1QA`/`C3` trend up (`padj = 0.057, 0.169`). However, **`MYF5` and `MYOD1` are NOT downregulated** in pooled `FSHD_vs_Control` (`MYF5 LFC = +0.20, padj = 0.75`; `MYOD1 LFC = -0.09, padj = 0.89`) or full `G1_vs_Control` (`padj = 0.60, 0.96`)—that claim reflects only the 2-sample G1 outlier comparison (`01-0037` and `32-0016`). In `G2_vs_Control` (`n = 5`), only `KHDC1L` (`padj = 0.0026`) is significant among the 4 biomarkers after batch adjustment. | Strong agreement on Fig. 4 & 5 immune/ECM upregulation (18/18); does **not** generalize for `MYF5`/`MYOD1` beyond the 2 outliers |

## What is missing to reproduce the paper

- **Stated in the paper but not matching the deposited data:**
  1. **Accession placeholder in the published text:** Materials & Methods prints `"GEO series GSExxxxx"` instead of `GSE115650`.
  2. **Sample ID typo in GEO metadata (`GSM3186680`):** `char:sample_id` is `"01-0022"` whereas both the raw count matrix column header and GEO `title` are `"01-0022-1"`, silently dropping one Group 3 sample if joined on `char:sample_id` (`results/step1_audit/counts_header_check.txt`).
  3. **Spearman correlation mismatch between paper and GEO:** Even using the authors' own deposited `char:rnaseq.score`, GEO yields `r_s = 0.555` (`stir`), `0.584` (`path.score`), `0.392` (`t1`), and `0.226` (`fat.fraction`), whereas the paper reports `0.61`, `0.63`, `0.49`, and `0.34` (`results/step4_comparison/score_correlations.csv`).
  4. **Missing cohort covariates described in the paper:** The paper reports control age, sex, Rochester site, familial relationship, and exact biopsied muscle types (`quadriceps`, `gastrocnemius`, `tibialis anterior`, `hamstring`), yet none of these control covariates or muscle-type labels are deposited in GEO (`results/step1_audit/missing_values.csv`).
  5. **Minor software/file typos:** Paper cites `Tophat-21.0` (likely TopHat 2.1.0); GEO names the normalized counts file `GSE115650_biosy_normalized_genecounts.csv.gz` (`biosy`).
- **Not stated anywhere, decided by me:**
  1. **Low-count gene filter:** Paper gives no pre-filtering threshold; I kept genes with raw count ≥ 10 in ≥ 5 samples (smallest subgroup G2 = 5; retains 20,455 genes and all 4 biomarkers).
  2. **DESeq2 design formula and thresholds:** Paper states neither design formula, batch handling, nor `padj`/LFC cutoffs; I used `~ batch + condition` and `~ batch + group` at `padj < 0.05` (with unadjusted sensitivity comparison in `results/step3_de/design_comparison.csv`).
  3. **PCA gene selection and transform:** Paper does not specify gene count or transformation for Fig. 3; I used `log2(CPM + 1)` on the top 2,000 most variable genes and verified invariance across `n_top = 500, 2000, 5000, 20455` (`|r(PC1)| ≥ 0.995`, `results/step2_qc/pca_ntop_sensitivity.csv`).
  4. **Statistical test for Fig. 2 (MRI-normal vs. STIR+):** Paper gives `P < 0.001` without naming the test or SD definition; I reported both Mann-Whitney U (`p = 7.47e-4`) and Welch's t-test (`p = 9.27e-5`) and noted the sample vs. population SD discrepancy.
- **Stated and matching, but I could not apply it:**
  1. **DESeq2 `rlog` transformation:** Explicitly named in Methods for the 4-gene score, but not implemented in PyDESeq2 v0.5.4; substituted PyDESeq2 VST (`r_s = 0.996` with deposited score).
  2. **R 3.4 / Bioconductor 3.5 / GOSeq / full 54-gene Table S2 list:** This practical runs in Python (`uv` + PyDESeq2) from GEO + GENCODE v24 without R/Bioconductor 3.5 or the separate publisher supplementary archive; therefore GOSeq GSEA and the remaining 50 genes of Table S2 were not re-run.

## What the design allows the paper to claim

Differences between the FSHD biopsies (`n = 34`) and control biopsies (`n = 9`) **other than FSHD**, and whether GEO lets us adjust for each:

- **Sequencing batch (`char:batch`) and library depth:** Batches I and II contain only FSHD samples (0 Controls); Batch III has ~2.5× the median depth of Batch IV (71.8M vs. 28.0M). **Partially adjustable:** `char:batch` is in GEO and included in `~ batch + factor`, but zero controls in Batches I & II make full separation of Batch I (4/6 G4) from disease impossible.
- **Anatomical muscle biopsied:** All 9 controls are **quadriceps**; FSHD biopsies are 14 gastrocnemius, 13 tibialis anterior, 6 quadriceps, 1 hamstring. **Not adjustable** (muscle name is absent from GEO).
- **Subject age:** FSHD mean 54 yr (range 20–75) vs. control mean 35 yr (range 19–56). **Not adjustable** (`char:age` is `NA` for all 9 controls on GEO).
- **Subject sex:** FSHD 35% female vs. controls 67% female (6F/3M). **Not adjustable** (`char:gender` is `NA` for all 9 controls on GEO).
- **Collection site and biopsy needle:** Controls all banked at Rochester (UCH-modified Bergstrom needle); FSHD split across Seattle (regular Bergstrom needle) and Rochester. **Not adjustable** (site is absent from GEO).
- **Familial non-independence:** Controls are unaffected spouses, parents, or siblings of FSHD patients. **Not adjustable** (no family ID on GEO).
- **Targeted MRI biopsy selection bias:** STIR+ muscles were preferentially biopsied in FSHD subjects (Methods), whereas controls had healthy baseline quadriceps; additionally, `32-0016` has high fatty replacement (`fat.fraction = 0.43`), shifting tissue cell-type composition toward adipocytes/fibroblasts. **Not adjustable** between FSHD and controls (MRI variables are `NA` for controls).

**Evaluation of one paper conclusion — *"RNA expression changes associated with extracellular matrix, immune response and inflammatory response were elevated in FSHD muscle with only mildly abnormal pathology and very low or undetectable expression of DUX4-regulated genes [Group 1]"*:**
My analysis **partially supports** the presence of strong ECM/immune elevation in FSHD overall (18/18 Fig. 4–5 genes are significantly up in batch-adjusted `FSHD_vs_Control`, and `TIMP1`, `CDKN1A`, `COL1A1`, `SFRP2` are already up in `G1_vs_Control`), and independent capillary MAC immunostaining (Fig. 6) adds biological plausibility. **However, the RNA-seq design alone cannot establish that Group 1 transcriptional differences are specific to early FSHD disease rather than confounding**: adjusting for batch alone eliminates 76% of `G1_vs_Control` DE genes (3,168 → 771), and the remaining 771 genes—heavily enriched for tendon/ECM markers (`COMP`, `TNMD`, `PRG4`, `TNC`) and senescence (`CDKN1A`)—are still completely confounded with **muscle type** (9/10 G1 biopsies are calf/shin vs. 9/9 quadriceps controls), **age** (+19 yr), **sex** (reversed ratio), and **two extreme outliers** (`01-0037` and fatty `32-0016`). By contrast, the paper's narrower biomarker claim—that the 4 DUX4 targets are absent/near-zero in controls and strongly enriched in STIR+ FSHD biopsies (`87%`)—is **well supported**, because zero/near-zero expression in normal quadriceps is corroborated by Group 1 gastrocnemius/TA biopsies also showing near-zero expression.

## What I would ask the authors

1. **GEO vs. paper correlation discrepancy:** Why do the Spearman correlations computed directly from your GEO-deposited `char:rnaseq.score` against `char:stir` (`0.555`), `char:path.score` (`0.584`), `char:t1` (`0.392`), and `char:fat.fraction` (`0.226`) differ from the published values (`0.61`, `0.63`, `0.49`, `0.34`)—did GEO deposit biopsy-site rather than whole-muscle MRI scores, or a different sample subset?
2. **Missing control covariates & muscle-type confounding:** Could you deposit the per-sample anatomical muscle type, study site, and control age/sex/family IDs on GEO so that the Group 1 vs. Control ECM/immune signature can be re-tested after adjusting for quadriceps vs. gastrocnemius/tibialis anterior and age?
3. **Exact DESeq2 design and batch handling:** What exact pre-filtering rule, DESeq2 design formula (specifically, whether sequencing batch I–IV was modeled given that Batches I and II have no controls), and adjusted p-value / fold-change cutoffs produced Supplementary Tables S4–S10?

## Choices I made and would defend

- **Fixed the GEO sample-ID join key (`title` instead of `char:sample_id`) with a hard failure check** in `scripts/step2_qc_exploration.py`, retaining all 43/43 samples rather than silently losing `GSM3186680` (`01-0022-1`).
- **Adjusted for sequencing batch (`~ batch + factor`) as the primary DE model while reporting the full unadjusted comparison (`results/step3_de/design_comparison.csv`)**: this transparently exposes both batch confounding (eliminating 3,209 likely confounded hits in FSHD and 2,411 in G1) and the structural limitation of zero controls in Batches I & II.
- **Used PyDESeq2 VST (`~ 1`) as the `rlog` substitute** for the 4-gene score, verified quantitatively against GEO (`Spearman r = 0.996`) and confirmed that the paper-vs-GEO correlation gap exists even for the authors' own deposited score.
- **Kept a transparent, traceable claim table (`paper/paper_claims.csv`, 40 rows)** drawn directly from Wang et al.'s main text and Figures 1, 4, and 5, separating what clearly reproduces (DUX4 biomarkers in G3–G4, Fig. 4–5 ECM/immune genes in FSHD) from what does not generalize (`MYF5`/`MYOD1` beyond the 2 outliers; G2 low power; unadjusted correlations).
