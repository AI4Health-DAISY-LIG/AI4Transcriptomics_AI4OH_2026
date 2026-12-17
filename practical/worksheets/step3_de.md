# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

- **Input matrix (which file, which filter):** `data/processed/counts_filtered.csv` (from Step 2, 43 samples after switching `load_counts()` to join on `title`; 19,258 / 27,506 genes kept [70.01%] with rule `>= 10` counts in `>= 9` samples).
- **Design formula:** Primary design retained: `~ batch + condition` (and `~ batch + group` for per-group contrasts), compared against the unadjusted design `~ condition` (and `~ group`).

- **Covariates included and why, or why not:** `char:batch` (levels I–IV) was included in the primary design because Batches I and II contain only FSHD samples (0 controls) while Batches III and IV mix both conditions, and library sizes track batch strongly. Adjusting for batch acts as a conservative filter, cutting significant genes by 36.50% to 75.02% across contrasts (with the caveat that Batches I–II have no matched controls).

- **Covariates you wanted and could not include, and why:** `char:age` and `char:gender` (missing for all 9 controls in GEO `missing_values.csv`), specific muscle type biopsied (all 43 labelled `muscle biopsy` in GEO `char:tissue`, whereas the paper reports controls are all quadriceps and FSHD biopsies span four muscles), recruitment site/needle type, genotype (FSHD1 vs. FSHD2), and CSS (absent per sample in GEO).

- **Number of samples per group:** Total = 43. Condition model: `Control = 9`, `FSHD = 34`. Group model: `Control = 9`, `G1 = 10`, `G2 = 5`, `G3 = 13`, `G4 = 6`.


## Results

### Primary design: `~ batch + condition` / `~ batch + group` (`results/step3_de/summary.txt`)

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 3,543 (18.40%) | 2,829 | 714 |
| Group 1 vs Control | 19,258 | 786 (4.08%) | 736 | 50 |
| Group 2 vs Control | 19,258 | 209 (1.09%) | 194 | 15 |
| Group 3 vs Control | 19,258 | 1,888 (9.80%) | 1,509 | 379 |
| Group 4 vs Control | 19,258 | 6,106 (31.71%) | 3,657 | 2,449 |

### Comparison design without batch: `~ condition` / `~ group` (`results/step3_de_nobatch/summary.txt`)

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control | 19,258 | 6,558 (34.05%) | 4,656 | 1,902 |
| Group 1 vs Control | 19,258 | 3,146 (16.34%) | 2,772 | 374 |
| Group 2 vs Control | 19,258 | 366 (1.90%) | 330 | 36 |
| Group 3 vs Control | 19,258 | 3,808 (19.77%) | 2,929 | 879 |
| Group 4 vs Control | 19,258 | 9,615 (49.93%) | 5,231 | 4,384 |


Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for `FSHD_vs_Control` (`~ batch + condition`), with log2 fold change:

| Gene ID | Symbol | baseMean | log2FoldChange | Linear FC | padj |
|---------|--------|----------|----------------|-----------|------|
| `ENSG00000105664.10` | `COMP` | 1057.20 | 7.6983 | 207.7x | 1.488e-11 |
| `ENSG00000124762.13` | `CDKN1A` | 1188.00 | 3.2735 | 9.7x | 3.044e-09 |
| `ENSG00000116690.12` | `PRG4` | 1298.80 | 4.6680 | 25.4x | 9.262e-08 |
| `ENSG00000188257.10` | `PLA2G2A` | 1359.00 | 5.9689 | 62.6x | 9.262e-08 |
| `ENSG00000041982.15` | `TNC` | 1829.70 | 3.3529 | 10.2x | 1.147e-07 |
| `ENSG00000000005.5` | `TNMD` | 195.91 | 5.1142 | 34.6x | 1.485e-07 |
| `ENSG00000082397.16` | `EPB41L3` | 770.30 | 1.6422 | 3.1x | 3.429e-07 |
| `ENSG00000198336.9` | `MYL4` | 342.50 | 3.9197 | 15.1x | 2.458e-06 |
| `ENSG00000123610.4` | `TNFAIP6` | 70.21 | 1.7521 | 3.4x | 2.549e-06 |
| `ENSG00000118523.5` | `CTGF` | 2490.40 | 2.1113 | 4.3x | 2.549e-06 |

*(Notable biological check: `COMP`, `CDKN1A`, and `PLA2G2A` are directly highlighted in Figure 5 of Wang et al., 2019, and `CCL18` [Fig. 4] and `SFRP2` [Fig. 5] appear among the additional top-15 volcano-plot labels. None of the four DUX4 biomarkers rank in the global top 10 because Group 1 FSHD biopsies have near-zero DUX4 target expression, increasing within-FSHD variance.)*

## Checks


- **Describe the p-value histogram (`pvalue_histogram_FSHD_vs_Control.png`):** Well-behaved anti-conservative shape: a tall, sharp spike near 0 (~4,700 genes in the `[0, 0.02]` bin, ~1,250–1,300 in the second bin), tapering smoothly to a largely flat plateau of ~160–240 genes per bin from `p ≈ 0.4` to `1.0` (no U-shape, no right-hand bump at 1), consistent with a genuine, widespread differential expression signal. The MA plot and volcano plot show strong upward asymmetry (`2,829` up [79.85%] vs. `714` down [20.15%]; largest positive hits up to `log2FC = 7.70` [`COMP`, `-log10(p) ≈ 15.1`], while down-regulated hits are mostly modest between `0` and `-2`).


- **With vs. without batch in the design (`padj < 0.05`):**

| Comparison | Both | No-batch only | Batch only | Jaccard | % of batch hits also in no-batch | % of no-batch hits dropped |
|------------|------|---------------|------------|---------|----------------------------------|----------------------------|
| `FSHD_vs_Control` | 3,498 | 3,060 | 45 | 0.530 | 98.73% | 46.66% |
| `G1_vs_Control` | 776 | 2,370 | 10 | 0.246 | 98.73% | 75.33% |
| `G2_vs_Control` | 179 | 187 | 30 | 0.452 | 85.65% | 51.09% |
| `G3_vs_Control` | 1,859 | 1,949 | 29 | 0.484 | 98.46% | 51.18% |
| `G4_vs_Control` | 5,912 | 3,703 | 194 | 0.603 | 96.82% | 38.51% |

  Adjusting for batch acts largely as a strict subsetting filter across contrasts (removing 38.51%–75.33% of unadjusted calls while keeping 96.82%–98.73% agreement on batch-adjusted calls except in the tiny `n = 5` `G2` group [85.65%, 30 newly significant]).

- **Group 1 vs. Controls:** `G1_vs_Control` yields **786** significant genes with batch adjustment (**3,146** without batch) — notably *more* than `G2_vs_Control` (209 / 366), partly because G1 has twice the sample size (`n = 10` vs. `n = 5`) and includes the two extreme outliers (`01-0037` and `32-0016`). Non-disease explanations include: (1) anatomical muscle-type mismatch (all 9 controls are quadriceps vs. 1 quadriceps, 4 gastrocnemius, and 5 anterior tibialis in G1 FSHD); (2) age mismatch (mean 35 years in controls vs. 54 years in FSHD patients, missing for controls in GEO); (3) sex mismatch (controls 6F/3M per paper vs. FSHD 12F/22M in GEO, missing for controls in GEO); (4) tissue composition / fatty infiltration (e.g., `32-0016` has fat fraction 0.4275 and adipocyte-enriched expression); and (5) residual batch / library-depth confounding because Batches I and II contain no controls.

- **Circularity note (`~ group`):** Because `group` (`G1`–`G4`) was defined from the four DUX4 target genes (`LEUTX`, `KHDC1L`, `TRIM43`, `PRAMEF2`), testing DUX4 target genes across these same groups against controls is circular (*double dipping*) and inflates their statistical significance.

## Decisions I made

- Ran both `~ <factor>` (`ADJUST_FOR_BATCH = False`, archived in `results/step3_de_nobatch/`) and `~ batch + <factor>` (`ADJUST_FOR_BATCH = True`, kept in `results/step3_de/`) on the full 43-sample, 19,258-gene matrix.

- Retained `~ batch + <factor>` as the primary conservative design because batch tracks sequencing depth and unadjusted models call 38.5%–75.3% extra genes that drop out upon batch adjustment (especially 75.33% in `G1_vs_Control`), while noting that Batches I–II lack controls and that muscle type, age, and sex could not be adjusted for.

- Highlighted the circularity of testing DUX4 target genes across `G1`–`G4` vs. Control, since those groups were defined by DUX4 target expression.