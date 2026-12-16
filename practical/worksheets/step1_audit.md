# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `GSE115650_all.soft.txt` | 13.5 MB | GEO series and sample metadata (43 GSM records) | Needed to extract conditions, batch, and clinical or MRI variables |
| `GSE115650_biopsy_genecounts.csv.gz` | 1.7 MB | Raw gene counts across 43 samples | Needed as input for PCA (Task 2) and PyDESeq2 (Task 4) |
| `gencode.v24.annotation.gtf.gz` | 38.7 MB | Human genome annotation (60,554 genes) | Needed to map Ensembl IDs to gene symbols (absent from GEO files) |
| `GSE115650_biopsy_FPKM.csv.gz`, `GSE115650_biosy_normalized_genecounts.csv.gz`, `GSE115650_biopsy.dds.rda.gz` | Listed on GEO (not downloaded) | Authors' FPKM, normalized counts, and DESeq2 R object | Not needed as primary input |

## Sample table

Number of samples: 43
Condition groups and counts: FSHD: 34, Control: 9
Variables available per sample (list the columns of `sample_table.csv`): `gsm`, `title`, `condition`, `instrument_model`, `char:subject status`, `char:age`, `char:gender`, `char:path.score`, `char:inflam`, `char:active`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:tissue`, `char:rnaseq.score`, `char:rnaseq.rank`, `char:sample_id`, `char:batch`
Variables that have a value for one condition only (see `missing_values.csv`): `char:age`, `char:gender`, `char:path.score` (32/34 FSHD), `char:inflam` (32/34 FSHD), `char:active` (32/34 FSHD), `char:stir`, `char:t1`, `char:fat.fraction`, `char:rnaseq.score`, `char:rnaseq.rank` (all 9 Controls have missing values for all clinical, demographic, MRI, pathology, and RNA-seq score variables). 

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 
The counts file has 43 columns matching all 43 GEO records on the `title` field (43/43 matched). However, matching on `char:sample_id` only matches 42/43 samples because the count column `01-0022-1` is recorded as `01-0022` in `char:sample_id`. I decided to join the count matrix and sample table on `title` so all 43 samples are kept.

## Cross-tabulations: condition against the other variables
1. `char:batch` (`results/step1_audit/crosstab_batch.csv`): Unbalanced across conditions (`Control`: 0 in Batch I, 0 in Batch II, 6 in Batch III, 3 in Batch IV, and `FSHD`: 5 in Batch I, 5 in Batch II, 16 in Batch III, 8 in Batch IV). It is a technical variable and therefore a **confounder**.
2. `instrument_model` (`results/step1_audit/crosstab_instrument_model.csv`): Balanced across conditions because all 43 samples were sequenced on `Illumina HiSeq 2500`. It is a technical variable.
3. `char:tissue` (`results/step1_audit/crosstab_tissue.csv`): Balanced across conditions because all 43 samples are labeled `muscle biopsy`. It is a technical variable.
4. `char:gender` (`results/step1_audit/crosstab_gender.csv`): Unbalanced in completeness because all 9 Control samples have missing values (`FSHD`: 12 female, 22 male, and `Control`: 9 missing). It is a biological variable.
5. `char:age` (`results/step1_audit/crosstab_age.csv`): Unbalanced in completeness because all 9 Control samples have missing values (`FSHD`: 2 in `[0,30)`, 5 in `[30,45)`, 14 in `[45,60)`, 13 in `[60,120)`, and `Control`: 9 missing). It is a biological variable.


## What the paper says about the samples and GEO does not

1. Specific anatomical muscle biopsied (the paper specifies tibialis anterior for most biopsies, whereas GEO only states `muscle biopsy`).
2. Sex and age of the 9 unaffected control subjects (reported in the paper's cohort description, completely missing in GEO).
3. Clinical severity scores (Ricci clinical severity score) and genetic diagnosis details (D4Z4 repeat length and FSHD1 vs FSHD2 status).

-

## FAIR score

Total: 19/30 (see `fair_score.md`). The two weakest criteria and why:
1. the deposited count matrix uses versioned GENCODE v24 Ensembl IDs without gene symbols, requiring external GTF annotation to match the gene names in the paper.
2. all 9 control biopsies lack demographic (age, sex) and clinical or MRI variables in GEO, and the exact biopsied muscle is omitted.

## Decisions I made
1. Keep all 43 samples by joining `sample_table.csv` and the count matrix on `title` rather than `char:sample_id`.
2. Map Ensembl IDs to gene symbols using GENCODE v24 (`gencode.v24.annotation.gtf.gz`).
3. Include `batch` in the PyDESeq2 design formula (`~ batch + condition` and `~ batch + group`) because `batch` is a technical confounder.
-
