# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

**How the paper computes the score, in your words, with the sentence you rely on:**
Wang et al. (2019) transform the gene counts with `DESeq2`'s regularized log (`rlog`) transformation, then compute each FSHD biopsy's score as the sum of the log2 expression differences relative to the control mean across the four DUX4 target biomarker genes (`LEUTX`, `KHDC1L`, `PRAMEF2`, and `TRIM43`).
*Exact sentence from Materials and Methods (p. 484):* `[TO CHECK in ddy364.pdf, p. 484: copy the exact verbatim sentence defining the rlog biomarker score.]`

**What you could not apply as stated, and the substitute you chose:**
`DESeq2::rlog` (R/Bioconductor 3.5; exact `DESeq2` version not stated) is not natively implemented in `PyDESeq2`. As a transparent Python substitute, I computed DESeq2 median-of-ratios size factors across all genes with strictly positive counts in all 43 samples, applied `log2(normalised_counts + 1)`, and summed each of the four biomarkers minus its mean across the 9 `Control` samples (`biomarker_score()` in `scripts/step4_compare_with_paper.py`). Because `log2(norm + 1)` does not apply low-count shrinkage like `rlog`, the absolute numeric scale is wider than GEO's `rnaseq.score`, but the sample ranking is almost identical.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | GEO `char:rnaseq.rank`: G1 = 10, G2 = 5, G3 = 13, G4 = 6 (total = 34 FSHD + 9 Controls = 43) | Same counts: G1 = 10, G2 = 5, G3 = 13, G4 = 6 (9 Controls, `0 = Control`). My score separates G1–G4 with zero overlap: G1 `[-0.51, 1.67]` (med `0.56`), G2 `[2.58, 5.23]` (med `4.68`), G3 `[10.00, 21.43]` (med `15.83`), G4 `[24.63, 32.28]` (med `27.96`) | Yes (identical counts and clean separation; wider scale expected without `rlog` shrinkage) |
| My score against the deposited score (Spearman) | Reference: GEO `char:rnaseq.score` (`n = 34` FSHD; range ~`0` to ~`21.3` on scatter plot) | Spearman `rho = 0.995` (`n = 34`) vs. `rnaseq.score`; `rho = 0.955` (`n = 34`) vs. `rnaseq.rank` (`results/step4_comparison/score_correlations.csv`, `score_mine_vs_deposited.png`) | Yes (near-perfect rank concordance; scale shift explained by `log2(norm + 1)` vs. `rlog`) |
| Biomarker expression in the controls | Fig. 1 (p. 478): `< 0.1 RPKM` in controls (elevated in FSHD Groups 2–4) | Composite `my_score` centered on Control mean (`n = 9`): min `-0.51`, median `-0.51`, max `1.90` (`01-0044`; 2nd `01-0042` = `0.84`, 3rd `01-0045` = `0.30`). Individual RPKM/FPKM values were not downloaded or recomputed | Partly / not directly comparable in RPKM; 8/9 controls remain far below G1 max (`1.67`), while `01-0044` (`1.90`) exceeds G1 max by `+0.23` (likely unshrunk low-count noise) |
| STIR-positive biopsies that express DUX4 targets | `[TO CHECK in ddy364.pdf: exact count / % of STIR+ biopsies reported as expressing DUX4 targets]` |Total `STIR+` (`char:stir > 0`) = `23/34` FSHD (`my_score` min `-0.51`, med `15.83`, max `32.28`). By group: G1 = `3`, G2 = `3`, G3 = `11`, G4 = `6` (vs. `STIR-`, `n = 11`: G1 = `7`, G2 = `2`, G3 = `2`, G4 = `0`). Thus **`20/23` (`87.0%`)** of `STIR+` biopsies fall in G2–G4 (vs. `4/11` [`36.4%`] of `STIR-`; two-sided Fisher exact `OR = 11.67`, `p = 4.79e-03`; PPV `87.0%`, NPV `63.6%`, sens `83.3%`, spec `70.0%`). For G3–G4 specifically: `17/23` (`73.9%`) of `STIR+` vs. `2/11` (`18.2%`) of `STIR-` (`OR = 12.75`, `p = 3.46e-03`). Proportion `STIR+` within each group rises monotonically: G1 `3/10` (`30.0%`), G2 `3/5` (`60.0%`), G3 `11/13` (`84.6%`), G4 `6/6` (`100.0%`). | `[TO CHECK after running crosstab and checking ddy364.pdf]` |
| Mean score in MRI-normal and in STIR-positive muscles | GEO `char:rnaseq.score`: MRI-normal (`STIR- & T1 = 0`, `n = 10`) mean `1.38` (SD `2.58`, med `0.43`); `STIR+` (`n = 23`) mean `7.67` (SD `5.85`, med `6.79`); All `STIR-` (`n = 11`) mean `1.84` (SD `2.88`, med `0.51`); sole `STIR- & T1 = 3` (`01-0022-1`) = `6.42`. Paper Fig. 2 text: `[TO CHECK exact values/p-value in ddy364.pdf]` | `my_score`: MRI-normal (`n = 10`) mean `2.86` (SD `5.75`, med `0.79`, range `[-0.51, 18.38]`); `STIR+` (`n = 23`) mean `15.41` (SD `9.81`, med `15.83`, range `[-0.51, 32.28]`); All `STIR-` (`n = 11`) mean `3.99` (SD `6.62`, med `0.85`). Ratio of means: `5.54x` deposited / `~5.39x` mine (MW `p = 1.23e-03` deposited, `7.47e-04` mine; Welch `p = 1.69e-04` deposited, `8.71e-05` mine). All `STIR-`: `4.16x` deposited / `~3.86x` mine (MW `p <= 1.99e-03`; Welch `p <= 4.83e-04`) | Yes (strong elevation in `STIR+` on both deposited and reproduced scores; verify exact Fig. 2 wording in `ddy364.pdf`) |
| Score against STIR rating (Spearman) | `[TO CHECK in ddy364.pdf: exact correlation value and p-value]` | `stir`: Spearman `rho = 0.573` (`n = 34`) | `[TO CHECK against ddy364.pdf]` |
| Score against pathology score (Spearman) | `[TO CHECK in ddy364.pdf: exact correlation value and p-value]` | `path.score`: Spearman `rho = 0.574` (`n = 32`). Also computed: `active` `0.692` (`n = 32`), `inflam` `0.665` (`n = 32`), `t1` `0.398` (`n = 34`), `fat.fraction` `0.241` (`n = 34`) | `[TO CHECK against ddy364.pdf]` |


The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
`[TO CHECK in ddy364.pdf: count every correlation with a p-value reported in Results / Figures / Tables (e.g., biomarker score vs. STIR, T1, fat fraction, pathology, inflammation, active disease, CSS, etc.), and check Materials and Methods for any Bonferroni, Holm, or Benjamini–Hochberg/FDR adjustment on those correlation p-values.]`
*(Note for my own outputs: `results/step4_comparison/score_correlations.csv` computes 8 Spearman correlations — `rnaseq.score`, `rnaseq.rank`, plus 6 MRI/pathology phenotypes — without reporting or correcting p-values.)*



## Differential expression

- **Paper:** Compares FSHD biopsies (and subgroups G1–G4, including the two G1 outliers `01-0037` and `32-0016`) against 9 control quadriceps biopsies. Pre-processing uses `Trimmomatic-0.32`, `Tophat-21.0` [typo for `2.1.0`] / `Bowtie2-2.2.6` against `hg38`, `GENCODE v24`, and `GenomicAlignment::summarizeOverlap` (`IntersectionStrict`); DE/enrichment uses `DESeq2` and `GOSeq` in `R/3.4` (`Bioconductor 3.5`; exact `DESeq2`/`GOSeq` versions, filtering threshold, and design formula: check `ddy364.pdf` p. 484 / GitHub). Highlights the 4 DUX4 biomarkers (Fig. 1), immune/complement genes (Fig. 4), ECM/inflammation genes (Fig. 5), and reduced `MYF5`/`MYOD1` in G1 outliers (pp. 478, 481).
- **My `results/`:** Runs `PyDESeq2` directly on the deposited raw count matrix (`GSE115650_biopsy_genecounts.csv.gz`, 43 samples, `19,258 / 27,506` genes kept with `>= 10` counts in `>= 9` samples). Five contrasts tested: `FSHD_vs_Control`, `G1_vs_Control`, `G2_vs_Control`, `G3_vs_Control`, and `G4_vs_Control`, using threshold `padj < 0.05` (Benjamini–Hochberg). Primary retained design is batch-adjusted (`~ batch + condition` / `~ batch + group`, in `results/step3_de/`): `FSHD_vs_Control` = `3,543` DEGs (`2,829` up, `714` down), `G1` = `786`, `G2` = `209`, `G3` = `1,888`, `G4` = `6,106`. Unadjusted comparison (`~ condition` / `~ group`, in `results/step3_de_nobatch/`): `FSHD` = `6,558`, `G1` = `3,146`, `G2` = `366`, `G3` = `3,808`, `G4` = `9,615`. Tested 24 curated gene claims in `paper/paper_claims.csv` (`results/step4_comparison/claims_vs_results_*.csv`).

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 43 RNA-Seq samples (34 FSHD + 9 Controls), out of 36 recruited FSHD (2 failed RNA-Seq; 3 inadequate histopathology; `32-0011` and `32-0016` lack pathology scores in GEO) | 43 samples (`Control = 9`, `FSHD = 34`: G1 = 10, G2 = 5, G3 = 13, G4 = 6), after fixing `load_counts()` join key from `char:sample_id` to `title` so `01-0022-1` is kept | Yes (after ID join fix) |
| Filtering | Not stated in Materials and Methods (p. 484) | `>= 10` counts in `>= 9` samples (`27,506 -> 19,258` genes kept, `70.01%`; `8,248` dropped, `29.99%`). All 4 DUX4 biomarkers retained | Cannot tell (unspecified in paper; my choice) |
| DE method and version | `DESeq2` (`R/3.4`, `Bioconductor 3.5`; exact `DESeq2` and `GOSeq` versions not stated) |`PyDESeq2` (`0.5.4`) on deposited raw counts (FASTQ alignment not re-run) | Partly (same negative-binomial GLM / Wald / BH framework, different tool and version) |
| Design and covariates | `[TO CHECK in ddy364.pdf p. 484 / GitHub: whether batch or any covariate was included in DESeq2]` | Primary: `~ batch + condition` / `~ batch + group` (cuts `36.50%–75.02%` of DEGs vs. unadjusted `~ condition` / `~ group`, keeping `96.82%–98.73%` overlap on batch hits except G2 `85.65%`). Age, sex, and muscle type absent/incomplete in GEO | `[TO CHECK against paper design formula]` |
| DUX4 target genes that differ in group 3 | `[TO CHECK in ddy364.pdf: total count of DUX4 target genes reported DE in G3]`; 4/4 core biomarkers elevated (Fig. 1) | Among the 4 DUX4 biomarkers tested (`LEUTX`, `KHDC1L`, `PRAMEF2`, `TRIM43`): **4/4 significant (`padj < 0.05`) and upregulated** in `G3_vs_Control` (`19/22` claimed genes sig, `22/22` same direction). *Caveat: circularity, since G3 was defined from these 4 genes.* Full DUX4 target list not separately tested | Yes on the 4 core biomarkers (full gene-set count not checked; circularity caveat applies) |
| DUX4 target genes that differ in group 4 | `[TO CHECK in ddy364.pdf: total count of DUX4 target genes reported DE in G4]`; 4/4 core biomarkers strongly elevated (Fig. 1) | Among the 4 DUX4 biomarkers tested: **4/4 significant (`padj < 0.05`) and upregulated** in `G4_vs_Control` (`22/22` claimed genes sig, `22/22` same direction). *Same circularity caveat.* | Yes on the 4 core biomarkers (full gene-set count not checked; circularity caveat applies) |
| Other genes the paper highlights, and their direction | Fig. 4 immune/complement (9 genes, **up**): `C1QA`, `C1QB`, `C2`, `C3`, `C7`, `CCL18`, `CD44`, `CTLA4`, `TIMP1`. Fig. 5 ECM/inflammation (9 genes, **up**): `CDKN1A`, `CIDEC`, `COL1A1`, `COL1A2`, `COL3A1`, `COMP`, `PLA2G2A`, `SAA1`, `SFRP2`. Text pp. 478 & 481 (G1 outliers vs. Control, **down**): `MYF5`, `MYOD1` | `FSHD_vs_Control`: **18/18** Fig. 4–5 genes sig & **up** (`COMP` `log2FC=7.70, padj=1.49e-11`, `CDKN1A` `3.27, 3.04e-09`, `PLA2G2A` `5.97, 9.26e-08` in global top 10). `G4`: **18/18** sig & **up**. `G3`: **15/18** sig & **up** (3 borderline NS, same dir: `COL1A2` `0.0592`, `C7` `0.0694`, `COL3A1` `0.0823`). `G2`: **4/18** sig & **up** (`CCL18`, `CDKN1A`, `COMP`, `SFRP2`; 14 NS all **up**, low power `n = 5`). `G1`: **13/18** sig & **up** (5 NS all **up**: `C1QA` `0.0554`, `COL1A2` `0.0657`, `C7` `0.0822`, `COL3A1` `0.0897`, `C3` `0.167`). `MYF5` (`-0.434, padj=0.594`, **down**, NS) & `MYOD1` (`+0.057, padj=0.961`, **up**, NS) tested across all 10 G1 biopsies rather than the 2 outliers alone | Yes for `FSHD_vs_Control` & `G4` (100%); mostly yes for `G3` (15/18 sig, 18/18 up); directional yes in `G1`/`G2` (low power in `G2`); no for `MYF5`/`MYOD1` (scope mismatch: all G1 vs. 2 outliers) |


## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
- not stated anywhere, decided by me (say what you chose);
- stated and matching, but I could not apply it (say why).

### Stated in the paper but not matching the deposited data
- Paper prints the placeholder accession `GSExxxxx` (Materials and Methods, p. 484) instead of `GSE115650`.
- Sample ID mismatch in GEO: `char:sample_id` lists `01-0022`, whereas the raw count matrix, GEO `title`, and Figs. 1 & 3 of the paper use `01-0022-1` (silently drops 1 FSHD biopsy — the sole `STIR- & T1 > 0` sample — if joining on `char:sample_id`).
- Control age (mean 35 years, range 19–56) and sex (6F/3M) are stated in the paper (Results, p. 477) but missing (`0/9`) in GEO.
- Per-sample muscle biopsied is stated as cohort totals in the paper (9 control quadriceps; 34 FSHD: 6 quadriceps, 14 gastrocnemius, 13 anterior tibialis, 1 hamstring, p. 478) but collapsed to `muscle biopsy` for all 43 samples in GEO `char:tissue`.
- Genotype (34 FSHD1, 2 FSHD2), relatedness of controls, Clinical Severity Score (mean 5, range 0–9), and recruitment site / biopsy needle (Seattle: 18 regular Bergstrom vs. Rochester: 18 UCH modified Bergstrom) are described in the paper but missing per sample in GEO.
- Paper reports 3 inadequate histopathology biopsies out of 36 recruited FSHD subjects (p. 477), while 2 of the 34 RNA-Seq FSHD samples (`32-0011`, `32-0016`) lack pathology scores in GEO.
- Typos in GEO metadata and file naming: `Tophat-21.0` (instead of `2.1.0`), `GSE115650_biosy_normalized_genecounts.csv.gz` (`biosy`), `Freidman`, and `Institutute`.
- Non-HGNC gene spellings in the paper text (`Myf5`, `MyoD` / `MYOD` instead of `MYF5` / `MYOD1`).

### Not stated anywhere, decided by me (say what you chose)
- **Raw-count low-expression filter threshold:** chose `>= 10` counts in `>= 9` samples (smallest group size = 9 Controls; `27,506 -> 19,258` genes).
- **PCA gene selection (`n_top`) and transformation:** chose `log2(CPM + 1)` on top `2,000` variable genes (sensitivity tested at `n_top = 500`: PC1 + PC2 = `75%` vs. `76.04%`, identical biological layout).
- **Exact `DESeq2`/`GOSeq` package versions and command-line parameters** for `Trimmomatic-0.32` / `Tophat` / `Bowtie2-2.2.6`: not re-aligned; started directly from deposited raw counts using `PyDESeq2`.
- **DE design formula / batch adjustment:** tested both `~ <factor>` and `~ batch + <factor>`, and retained `~ batch + <factor>` as the primary conservative design.
- **Pinned GitHub commit hash / DOI** for the TapscottLab repository: absent; re-implemented the workflow in the course Python scripts.
- **File-to-figure manifest / README:** absent on GEO (no mapping stating which of the four supplementary files feeds each figure/table); used `GSE115650_biopsy_genecounts.csv.gz` exclusively for QC, PCA, DE, and biomarker score.
- **Data licence / reuse terms:** absent in `series_record.txt` (paper states "All rights reserved"); used solely for educational reproducibility review.
- **Exact numeric fold-changes/p-values from supplementary tables** (not inside main PDF): curated 24 directional gene claims from main figures/text in `paper/paper_claims.csv`.

### Stated and matching, but I could not apply it (say why)
- **`DESeq2::rlog` transformation** for the 4-gene biomarker score (Methods, p. 484): not natively implemented in `PyDESeq2` (no R/DESeq2 environment used). Substituted with DESeq2 median-of-ratios size factors + `log2(norm + 1)` (`rho = 0.995` vs. deposited score; wider scale without low-count shrinkage).
- **Raw FASTQ pre-processing pipeline** (`Trimmomatic-0.32`, `Tophat`, `Bowtie2-2.2.6`, `GenomicAlignment::summarizeOverlap`): not re-run due to compute/time scope of this practical; used the deposited raw gene count matrix instead.
- **`GSE115650_biopsy.dds.rda.gz`:** tool-specific binary R object requiring R/Bioconductor (`DESeqDataSet`), not loaded in Python.


## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

Differences between the FSHD and Control biopsies other than the disease, and whether I could adjust for each one using the deposited GEO data:

- **Anatomical muscle type** — 9/9 Controls are quadriceps, whereas FSHD biopsies span quadriceps (6), gastrocnemius (14), anterior tibialis (13), and hamstring (1); G1 FSHD has 1 quadriceps, 4 gastrocnemius, and 5 anterior tibialis. **Could adjust? No** (`char:tissue` says only `muscle biopsy` for all 43 samples in GEO).
- **Age** — Controls average 35 years (range 19–56) vs. 54 years (range 20–75) in recruited FSHD subjects. **Could adjust? No** (missing for all 9 Controls in GEO).
- **Sex** — Controls are 6F/3M (paper, p. 477) vs. 12F/22M in the 34 FSHD RNA-Seq samples (GEO). **Could adjust? No** (missing for all 9 Controls in GEO).
- **Sequencing batch and library depth** — Batches I and II contain 0 controls; sequencing depth varies ~4.5-fold (~17M to ~80M) and tracks batch strongly. **Could adjust? Partially** (`char:batch` is present for all 43 and included in `~ batch + condition`, cutting DEGs by `36.5%–75.0%`, though Batches I–II have no matched controls).
- **Recruitment site and biopsy needle** — University of Washington / Seattle (18 subjects, regular Bergstrom needle) vs. University of Rochester (18 subjects, UCH modified Bergstrom needle). **Could adjust? No** (absent per sample in GEO).
- **Tissue composition / fatty infiltration and fibrosis** — e.g., FSHD sample `32-0016` has `fat.fraction = 0.4275` and adipocyte-enriched expression. **Could adjust? No** for FSHD vs. Control (`fat.fraction`, `t1`, and `stir` are missing for all 9 Controls).
- **Genetic relatedness and FSHD subtype** — Controls are unaffected spouses, parents, or siblings of FSHD individuals; FSHD cohort mixes 34 FSHD1 and 2 FSHD2 patients. **Could adjust? No** (absent per sample in GEO).
- **Circularity (*double dipping*) in group-level DE** — Groups G1–G4 were defined from the 4 DUX4 biomarker genes and then compared back to Controls on the same dataset, inflating significance for DUX4 targets in `G1`–`G4` vs. Control.

**One conclusion of the paper and how far my analysis supports it:**
*Conclusion:* **"Elevated MRI STIR signal identifies FSHD muscles with active disease and DUX4 target gene expression"** (GEO summary / Fig. 2).
- **Supported:** Within the 34 FSHD biopsies (avoiding FSHD-vs-Control confounding), `STIR+` muscles (`n = 23`) show markedly higher biomarker scores than MRI-normal (`STIR- & T1 = 0`, `n = 10`) muscles (deposited mean `7.67` vs. `1.38`, `5.54x`, MW `p = 1.23e-03`, Welch `p = 1.69e-04`; `my_score` `15.41` vs. `2.86`, `~5.39x`, MW `p = 7.47e-04`, Welch `p = 8.71e-05`) and all `STIR-` muscles (`n = 11`, MW `p <= 1.99e-03`). Score also correlates moderately with `stir` (`rho = 0.573`), `path.score` (`0.574`), `inflam` (`0.665`), and `active` (`0.692`).
- **Where support stops:** STIR status is not a perfect classifier — at least one MRI-normal (`STIR- & T1 = 0`) biopsy reaches `my_score = 18.38` (Group 3 range), and the sole `STIR- & T1 = 3` biopsy (`01-0022-1`) has a high score (`deposited = 6.42`, `my_score = 15.30`, Group 3). Furthermore, this single-cohort check cannot adjust for muscle type/site/fat fraction within FSHD, nor test specificity against non-FSHD inflammatory myopathies. Likewise, when comparing FSHD (especially G1) directly against Controls, confounding by muscle type, age, sex, and unbalanced batches prevents attributing all `786` G1 DEGs strictly to FSHD.


Then take one conclusion of the paper and say how far your analysis supports it.

## What I would ask the authors

Three questions at most.

1. Could you release the missing **per-sample covariates** — muscle biopsied, donor age, sex, recruitment site/needle type, FSHD1/FSHD2 genotype, and anonymised family IDs — confirm whether `01-0022` or `01-0022-1` is canonical, and correct the GEO placeholder/typos (`GSExxxxx`, `Tophat-21.0`, `biosy`)?

2. What exact **parameters, design formula, software versions, and file-to-figure manifest** were used (raw-count filtering threshold, PCA gene selection and `rlog`/`vst` settings, whether `char:batch` entered `DESeq2`, exact `DESeq2`/`GOSeq` versions, and the pinned GitHub commit hash)?

3. Did you apply **multiple-testing correction** across the reported MRI/pathology correlation p-values, and do the `FSHD_vs_Control` / `G1_vs_Control` DEG findings hold in a sensitivity analysis restricted to **quadriceps-only biopsies** and **Batches III–IV** (the only batches with controls), with and without the two G1 outliers (`01-0037`, `32-0016`)?

## Choices I made and would defend

-- **Joined raw counts to sample metadata on `title` instead of `char:sample_id`:** silently rescued sample `01-0022-1`, which turned out to be the dataset's sole `STIR- & T1 > 0` biopsy (`deposited_score = 6.42`, Group 3).
- **Used `>= 10` counts in `>= 9` samples (smallest group = 9 Controls):** removes low-count noise (`27,506 -> 19,258` genes, `70.01%` kept) while retaining all four DUX4 biomarkers.
- **Ran both `~ <factor>` and `~ batch + <factor>` and kept the batch-adjusted model as primary:** batch tracks sequencing depth ~4.5-fold and unadjusted models inflate DEG calls by `36.50%–75.02%` (most sharply in `G1_vs_Control`), while batch-adjusted calls remain `96.82%–98.73%` subsets of unadjusted calls (except tiny `n = 5` G2 at `85.65%`).
- **Documented DESeq2 median-of-ratios + `log2(norm + 1)` as an explicit substitute for `DESeq2::rlog`:** reproduced the authors' ranking (`rho = 0.995`) without hiding the expected scale difference from missing low-count shrinkage.
- **Tested `n_top = 500` vs. `2,000` in PCA:** confirmed the biological layout and outliers (`32-0016`, `01-0037`, `32-0009`) are stable (`PC1 + PC2 = 75%` vs. `76.04%`).
- **Paired non-parametric (Mann–Whitney U, Spearman) and Welch tests for the Figure 2 check:** accounts for skewed scores and unequal variances between `STIR+` and `STIR-` muscles.
- **Refused to invent missing supplementary values:** curated 24 directional claims directly from the main figures/text (`paper/paper_claims.csv`), flagged the circularity of DUX4 genes across G1–G4, and flagged the scope mismatch for `MYF5`/`MYOD1` (pooled G1 vs. 2 outliers).
