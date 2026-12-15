# Step 5: reproducibility metrics and the coded measure

*Extra worksheet, not in the template of the practical. It records the numbers of Part 2 of my report.*

## Metrics

Computed by `scripts/step5_reproducibility_metrics.py`, saved in `results/step5_reproducibility/metrics.csv`.

| Metric | Value |
|--------|-------|
| Spearman, my score against the deposited score | 0.996 (n = 34) |
| Genes of Figures 4 and 5 up with padj < 0.05 | group 1: 13/18, group 2: 4/18, group 3: 15/18, group 4: 18/18 |
| Jaccard index of the gene lists with and without batch | FSHD 0.53; group 1 0.25, group 2 0.45, group 3 0.48, group 4 0.60 |
| Analysis parameters stated in the paper (`paper/analysis_parameters.csv`) | 6/14; 12/14 with the authors' GitHub code |
| FAIR score | 22/30 |

## The authors' rule

Their code (https://github.com/TapscottLab/FSHD-Biopsy-RNA-seq, commit 90cd343) keeps genes with more than 20 counts in total, fits each group and the controls with `~ pheno_type`, and calls a gene at padj < 0.05 and abs(log2FC) >= 2. With this rule I find 302 genes for group 2 against the controls (`authors_rule.csv`); a comment in their `scripts/DEAnalysisByCluster.R` (line 220) says 306.

## The measure: `scripts/run_all.py`

One command runs the six scripts and stops at the first problem: a downloaded file that changed (`checksums.sha256`), a sample lost in the join, a key number that does not come out again.

Tests:

- Normal run: all checks passed, about 3 minutes after the downloads.
- Join changed back to `char:sample_id` in step 2: `[FAIL] no sample lost in the join: 42 of 43 kept, lost: ['01-0022-1']`.
- One byte added to the count file: `[FAIL] GSE115650_biopsy_genecounts.csv.gz is the file used in the report (sha256)`.

Cost of the lost sample (`lost_sample.csv`): FSHD vs Control gives 3 395 significant genes with 42 samples and 3 543 with 43; 3 308 are shared.

What the rerun showed: the PCA scores changed slightly (up to 0.12) between two runs, because the default PCA solver of scikit-learn is random on a table of this size. I set `svd_solver="full"` in step 2; two runs now give the same file.
