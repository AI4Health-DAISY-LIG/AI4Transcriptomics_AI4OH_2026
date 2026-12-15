# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `data/raw/GSE115650_all.soft.txt` | 13.5 MB | GEO series record and 43 GSM sample metadata blocks | Needed to build `sample_table.csv`, audit confounders/missingness, and retrieve deposited scores/MRI/pathology fields |
| `data/raw/GSE115650_biopsy_genecounts.csv.gz` | 1.6 MB (1.7 MB) | Raw integer gene counts (`int64`, 27,506 genes × 43 samples) | Required raw count input for Step 2 (QC/PCA), Step 3 (PyDESeq2), and Step 4 (biomarker score) |
| `data/raw/gencode.v24.annotation.gtf.gz` | 37 MB | GENCODE v24 human gene annotation (60,554 genes) | Needed because GEO provides no Ensembl-ID-to-gene-symbol mapping (extracted into `data/processed/gene_names.csv`, 3.3 MB) |
| `GSE115650_biopsy_FPKM.csv.gz`, `GSE115650_biosy_normalized_genecounts.csv.gz`, `GSE115650_biopsy.dds.rda.gz` | Not downloaded (`--optional` not used) | Authors' FPKM, normalized counts (note typo `biosy`), and R DESeqDataSet | Not needed for PyDESeq2, which requires raw integer counts |

*(Download note: `ftp.ebi.ac.uk` refused IPv6 on Python `urllib`, so `gencode.v24.annotation.gtf.gz` was fetched over IPv4 via `curl -4` into `data/raw/`, after which untouched `scripts/step1_fetch_and_audit.py` ran cleanly.)*

## Sample table

- **Number of samples:** 43 GSM records (`results/step1_audit/sample_table.csv`).
- **Condition groups and counts:** `FSHD`: 34 (Groups 1–4 by `char:rnaseq.rank`: G1 = 10, G2 = 5, G3 = 13, G4 = 6); `Control`: 9.
- **Variables available per sample (49 columns in `sample_table.csv`):** `gsm`, `title`, `geo_accession`, `status`, `submission_date`, `last_update_date`, `type`, `channel_count`, `source_name_ch1`, `organism_ch1`, `taxid_ch1`, `char:subject status`, `char:age`, `char:gender`, `char:path.score`, `char:inflam`, `char:active`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:tissue`, `char:rnaseq.score`, `char:rnaseq.rank`, `char:sample_id`, `char:batch`, `growth_protocol_ch1`, `molecule_ch1`, `extract_protocol_ch1`, `data_processing`, `platform_id`, `contact_*` (9 columns), `instrument_model`, `library_selection`, `library_source`, `library_strategy`, `relation`, `supplementary_file_1`, `series_id`, `data_row_count`, `condition`.
- **Variables with a value for FSHD only (0/9 in Controls; `results/step1_audit/missing_values.csv`):** `char:age` (34/34 FSHD, 0/9 Control), `char:gender` (34/34, 0/9), `char:stir` (34/34, 0/9), `char:t1` (34/34, 0/9), `char:fat.fraction` (34/34, 0/9), `char:rnaseq.score` (34/34, 0/9), `char:rnaseq.rank` (34/34, 0/9), and `char:path.score`, `char:inflam`, `char:active` (32/34 FSHD — 2 FSHD biopsies missing histology — and 0/9 Control).

## Do the counts match the sample table?

- `results/step1_audit/counts_header_check.txt` shows 43 columns in the counts file and 43 GSMs in GEO.
- Matching on **`title`** aligns **43/43** samples cleanly.
- Matching on **`char:sample_id`** (the starter default in Step 2) matches only **42/43**: the count matrix column **`01-0022-1`** corresponds to `GSM3186680` (`title = 01-0022-1`, Group 3 FSHD male, batch III, `rnaseq.score = 6.4209`), whose `char:sample_id` is erroneously stored as **`01-0022`** (missing `-1`).
- **Decision:** Join counts and metadata on GEO **`title`** in Step 2 and enforce a strict assertion that raises an error if any sample is unmatched or dropped.

## Cross-tabulations: condition against the other variables

See `results/step1_audit/crosstabs.md` and `results/step1_audit/crosstab_*.csv`:

- **`char:batch` (`crosstab_batch.csv`) — Technical, UNBALANCED CONFOUNDER:** Batches I (5 FSHD, 0 Control) and II (5 FSHD, 0 Control) contain **zero controls**; all 9 controls sit in Batch III (6 Control, 16 FSHD) and Batch IV (3 Control, 8 FSHD). Even worse across FSHD groups, 4/6 Group 4 biopsies sit in Batch I (0 controls).
- **`instrument_model` (`crosstab_instrument_model.csv`) — Technical, balanced:** All 43/43 biopsies were sequenced on `Illumina HiSeq 2500` (not a confounder).
- **`char:tissue` (`crosstab_tissue.csv`) — Technical/anatomical, appears balanced in GEO but actually CONFOUNDED per the paper:** GEO labels all 43/43 samples generically as `muscle biopsy`, hiding that all 9 controls are quadriceps whereas FSHD biopsies span 4 muscles (see below).
- **`char:gender` (`crosstab_gender.csv`) — Biological, CANNOT BE CHECKED IN GEO:** 12 female / 22 male in FSHD, but missing (9/9) for Controls in GEO (the paper states controls are 6 female / 3 male — reversed sex ratio vs. FSHD!).
- **`char:age` (`crosstab_age.csv`) — Biological, CANNOT BE CHECKED IN GEO:** FSHD ages span 20–75 (2 in [0,30), 5 in [30,45), 14 in [45,60), 13 in [60,120)), while all 9 Controls are missing in GEO (the paper states control mean age is 35 years, range 19–56 — 19 years younger than FSHD mean 54 years!).

## What the paper says about the samples and GEO does not

From Wang et al. (2019), *Results (Study cohort, DUX4 candidate biomarkers)* and *Materials and Methods*:

- **Exact muscle biopsied (anatomical confounder):** All 9 controls came from **quadriceps** only, whereas the 34 sequenced FSHD biopsies came from **quadriceps (6), gastrocnemius (14), tibialis anterior (13), and hamstring/biceps femoris (1)** — none of these muscle labels appear in GEO.
- **Control demographics:** Controls were 6 females / 3 males with mean age 35 years (range 19–56) vs. FSHD 34% female with mean age 54 years (range 20–75) — completely absent from GEO.
- **Familial relatedness of controls (non-independence):** Controls were *"unaffected spouses, parents or siblings of FSHD individuals"* evaluated at the University of Rochester; GEO does not identify which controls are genetically related to which FSHD patients (potential genetic correlation in a hereditary disease).
- **Clinical site and biopsy needle:** 36 FSHD subjects were recruited across 2 sites (18 Seattle, 18 Rochester; regular vs. UCH-modified Bergstrom needle), while all 9 controls were banked at Rochester only; site is not an explicit GEO field (only hinted by `01-` vs `32-` ID prefixes).
- **Genotype and clinical severity:** FSHD1 (34) vs. FSHD2 (2) genetic status, D4Z4 repeat length, Clinical Severity Score (CSS, mean 5, range 0–9), and quantitative strength are reported in the paper / Table S1 but omitted from GEO.
- **RNA quality (RIN) & sequencing QC:** Neither RIN nor per-sample mapping/duplication metrics are deposited in GEO.

## FAIR score

Total: **22/30** (see `worksheets/fair_score.md`). The two weakest criteria and why:
1. **R1 (0/2 — No licence):** Neither GEO nor the paper grants an explicit reuse licence for the deposited data.
2. **F2, F3 & R2 (1/2 each):** Controls lack age, sex, muscle type, and relatedness in GEO (F2); the published paper prints `GSExxxxx` instead of `GSE115650` (F3); and neither GEO nor Methods specifies count pre-filtering, DESeq2 design formulas, or DE significance thresholds (R2).

## Decisions I made

- Join counts and GEO metadata on **`title`** instead of `char:sample_id` so GSM3186680 (`01-0022-1`) is not silently dropped, and enforce an explicit join-integrity check in Step 2.
- Treat **`char:batch`** as a confirmed unbalanced technical confounder and test both `~ <factor>` and `~ batch + <factor>` in Step 3.
- Document missing control covariates (`age`, `gender`, muscle type, family relatedness) as unadjustable confounders/limitations rather than attempting to impute them.
