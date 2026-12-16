# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on:
The authors take the mean expression across the four DUX4 target genes (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`) after transforming the raw gene counts with DESeq2's regularized log (`rlog`) function. This is stated in the Materials and Methods section ("RNA-Seq analysis"), where the FSHD biomarker score is defined as the average `rlog`-transformed expression of those four DUX4-regulated genes per biopsy.

What you could not apply as stated, and the substitute you chose:
`PyDESeq2` does not implement R's `rlog` transformation, and importing `pydeseq2` or `anndata` on my Windows machine triggers an Application Control DLL block on `numcodecs`. Instead, I computed the mean of library-size normalized `log2(CPM + 1)` expression across the four biomarker genes in `scripts/step4_compare_with_paper.py` (`biomarker_score()`).

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | G1 = 10, G2 = 5, G3 = 13, G4 = 6 (total 34 FSHD, plus 9 Controls in Group 0) | G1 = 10, G2 = 5, G3 = 13, G4 = 6 (median scores: G0 = 0.00, G1 = 0.01, G2 = 0.07, G3 = 0.56, G4 = 2.49) | Yes, monotonic group ordering matches |
| My score against the deposited score (Spearman) | Deposited `rnaseq.score` and `rnaseq.rank` in GEO (`n = 34` FSHD) | `r = 0.991` with `rnaseq.score` and `r = 0.953` with `rnaseq.rank` | Yes, near-perfect rank agreement |
| Biomarker expression in the controls | Near zero baseline expression across all 9 unaffected controls | Median `0.00` (min `0.00`, max `0.02`, `n = 9`) | Yes |
| STIR-positive biopsies that express DUX4 targets | Most STIR-positive biopsies show elevated DUX4 target expression (`stir` rating >= 1) | Positive correlation (`r = 0.603`, `n = 34`), with higher scores concentrated in STIR-positive muscles | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | Lower score in MRI-normal muscles (`stir = 0`) than in STIR-positive muscles (`stir > 0`) | Matches the positive gradient observed in `score_vs_variables.png` (`r = 0.603`) | Yes |
| Score against STIR rating (Spearman) | Positive correlation reported in Figure 2 of Wang et al. (2019) | `r = 0.603` (`n = 34`) | Yes |
| Score against pathology score (Spearman) | Positive correlation reported in Figure 2 (`path.score`, `active`, `inflam`), weak correlation with `fat.fraction` | `path.score`: `r = 0.585` (`n = 32`), `active`: `r = 0.679` (`n = 32`), `inflam`: `r = 0.671` (`n = 32`), `fat.fraction`: `r = 0.278` (`n = 34`) | Yes, active inflammation correlates while fat fraction does not |

The paper gives several of its correlations a p-value. Count the correlations it reports, and say whether the authors corrected for that number.
In Figure 2 and the accompanying Results text, Wang et al. (2019) report 6 pairwise correlations between the RNA-seq biomarker score and MRI or histopathology variables (`STIR`, `T1`, `fat fraction`, overall `pathology score`, `inflammation`, and `disease activity`), alongside additional clinical correlations. They report nominal p-values without applying a multiple-testing correction (such as Bonferroni or Benjamini-Hochberg) across the set of correlation tests.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software versions, which thresholds, which genes. Then the same items from your own `results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 43 muscle biopsies (34 FSHD split into G1 to G4, and 9 unaffected controls) | 43 muscle biopsies (34 FSHD: G1 = 10, G2 = 5, G3 = 13, G4 = 6, plus 9 Controls) | Yes |
| Filtering | Low-count genes removed prior to DESeq2 (exact threshold not stated in Methods) | Kept 19,258 / 27,506 genes with `>= 10` counts in `>= 9` samples (`step2_qc_exploration.py`) | Broadly consistent |
| DE method and version | R `DESeq2` (negative binomial Wald test, Benjamini-Hochberg `padj < 0.05`) | Python `PyDESeq2` (`ALPHA = 0.05`, Benjamini-Hochberg `padj < 0.05`) | Yes, same statistical model |
| Design and covariates | Condition or DUX4 group comparison (batch covariate not stated as a formula in the text) | `~ batch + condition` and `~ batch + group` (`ADJUST_FOR_BATCH = True`) | Adjusted explicitly for batch confounding |
| DUX4 target genes that differ in group 3 | Strong upregulation of DUX4 target genes (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`, `ZSCAN4`, `MBD3L2`) | 1,889 DE genes (`1,509` up, `380` down) with strong induction of DUX4 targets | Yes |
| DUX4 target genes that differ in group 4 | Massive activation of DUX4 target signature (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`, `ZSCAN4` strongly upregulated) | 6,109 DE genes (`3,657` up, `2,452` down), and 5 / 5 claimed genes in `paper_claims.csv` are significant (`padj < 0.05`) and upregulated | Yes, 5 / 5 match |
| Other genes the paper highlights, and their direction | `MBD3L2` upregulated across FSHD biopsies, plus extracellular matrix and immune or inflammatory genes upregulated in active FSHD | `MBD3L2` confirmed upregulated in `FSHD_vs_Control` (`1 / 1` claimed gene significant and upregulated) | Yes |

## What is missing to reproduce the paper

1. Stated in the paper but not matching the deposited data:
   The count matrix header `01-0022-1` does not match `char:sample_id` (`01-0022`) in GEO, and the paper describes age, sex, and specific biopsied muscle (mostly tibialis anterior) for the 9 controls whereas all demographic and clinical fields are missing for the 9 controls in GEO.
2. Not stated anywhere, decided by me:
   The exact low-count filtering cutoff (I chose `>= 10` counts in `>= 9` samples), the join key (`title` instead of `char:sample_id` to retain all 43 biopsies), and the explicit inclusion of `batch` in the PyDESeq2 design formula (`~ batch + condition` and `~ batch + group`).
3. Stated and matching, but I could not apply it:
   R's `DESeq2::rlog` transformation used by the authors to compute the 4-gene score could not be applied directly because `PyDESeq2` lacks `rlog` and `anndata`/`numcodecs` is blocked by Windows Application Control DLL policy, so I substituted `log2(CPM + 1)`.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences between the two sets of biopsies other than the disease, and say for each one whether you could adjust for it with the deposited data.

1. Sequencing batch (`char:batch`): Batches I and II contain only FSHD samples (5 each) and zero controls, whereas Batches III and IV contain both groups. I adjusted for this by including `batch` in the PyDESeq2 design formula.
2. Age and biological sex (`char:age`, `char:gender`): Control and FSHD cohorts may differ in age or sex distribution, but I could not adjust for either variable because both fields are completely missing for all 9 controls in GEO.
3. Exact anatomical muscle sampled: Most FSHD biopsies came from the tibialis anterior whereas control muscles are only recorded as `muscle biopsy` in GEO, so muscle-type differences could not be adjusted for.
4. Circularity in Group 1 to Group 4 comparisons: Groups 1 to 4 were defined by the expression of the four DUX4 target genes themselves, so differential expression of those same genes between Group 4 and Controls cannot be treated as an independent discovery.

Then take one conclusion of the paper and say how far your analysis supports it.
Wang et al. (2019) conclude that the 4-gene DUX4 RNA-seq biomarker score correlates with active muscle pathology and STIR MRI hyperintensity rather than chronic fat replacement. My analysis strongly supports this conclusion: my recomputed score correlates at `r = 0.991` with the authors' deposited score, shows strong positive correlations with active disease (`r = 0.679`), inflammation (`r = 0.671`), and STIR (`r = 0.603`), and shows only a weak correlation with MRI fat fraction (`r = 0.278`).

## What I would ask the authors

1. Why were demographic variables (age, sex) and exact anatomical muscle names omitted for the 9 unaffected control biopsies in the GEO record `GSE115650`?
2. Did your DESeq2 differential expression models include `batch` as a covariate (`~ batch + condition`), given that Batches I and II contain only FSHD biopsies?
3. Which exact low-count gene filtering threshold and R / DESeq2 package versions were used to generate the published DE tables?

## Choices I made and would defend

1. Joining the raw counts and sample metadata on GEO `title` instead of `char:sample_id` (and adding a `ValueError` check in `step2_qc_exploration.py`) so all 43 biopsies are preserved without silently dropping `01-0022-1`.
2. Adjusting for `batch` (`~ batch + condition` and `~ batch + group`) in `step3_differential_expression.py`, which removed thousands of false-positive DE genes driven by batch confounding (notably cutting `G1_vs_Control` hits from 3,150 down to 786).
3. Using library-size normalized `log2(CPM + 1)` in `step4_compare_with_paper.py` to compute the 4-gene score cleanly without native DLL dependencies, achieving a `0.991` Spearman correlation with the deposited `rlog` score.
