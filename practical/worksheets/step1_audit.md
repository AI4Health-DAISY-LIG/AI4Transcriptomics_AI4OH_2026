# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `GSE115650_all.soft.txt` | 13,509,354 bytes (13.51 MB) | GEO series and sample metadata | To build the sample table and check sample identifiers and missing values. |
| `GSE115650_biopsy_genecounts.csv.gz` | 1,691,573 bytes (1.69 MB) | Raw gene counts for 43 muscle biopsies | Input for quality control and differential expression analysis. |
| `gencode.v24.annotation.gtf.gz` | 38,708,036 bytes (38.71 MB) | GENCODE v24 gene annotation | To map gene IDs to gene symbols and identify the paper’s biomarkers. |

## Sample table

Number of samples: 43
Condition groups and counts: 34 FSHD and 9 controls
Variables available per sample (list the columns of `sample_table.csv`): 
gsm, title, geo_accession, status, submission_date, last_update_date,
type, channel_count, source_name_ch1, organism_ch1, taxid_ch1,
char:subject status, char:age, char:gender, char:path.score, char:inflam,
char:active, char:stir, char:t1, char:fat.fraction, char:tissue,
char:rnaseq.score, char:rnaseq.rank, char:sample_id, char:batch,
growth_protocol_ch1, molecule_ch1, extract_protocol_ch1, data_processing,
platform_id, contact_name, contact_email, contact_laboratory,
contact_department, contact_institute, contact_address, contact_city,
contact_state, contact_zip/postal_code, contact_country, instrument_model,
library_selection, library_source, library_strategy, relation,
supplementary_file_1, series_id, data_row_count, condition.

Variables that have a value for one condition only (see `missing_values.csv`): 
`char:age`,`char:gender`, `char:stir`, `char:t1`, `char:fat.fraction`,
`char:rnaseq.score` and `char:rnaseq.rank` were available for all 34 FSHD
samples and none of the controls.

`char:path.score`, `char:inflam` and `char:active` were available for 32 of 34 FSHD samples and none of the controls.


## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 
The count matrix contained 43 sample columns and GEO contained 43 GSM
records. Matching on GEO `title` matched all 43 samples. Matching on
`char:sample_id` matched 42 because the count column `01-0022-1` appears
as `01-0022` in `char:sample_id`. I used GEO `title` to align the metadata
to the count columns and retained all 43 samples.


## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.
| Variable | Control (n = 9) | FSHD (n = 34) | Interpretation |
|----------|-----------------|---------------|----------------|
| Batch (`char:batch`) | I: 0, II: 0, III: 6, IV: 3 | I: 5, II: 5, III: 16, IV: 8 | Technical confounder. Controls occur only in batches III and IV, while FSHD samples occur in all four batches. |
| Sequencing instrument (`instrument_model`) | Illumina HiSeq 2500: 9 | Illumina HiSeq 2500: 34 | Technical variable. The instrument model is the same in both conditions. |
| Tissue (`char:tissue`) | Muscle biopsy: 9 | Muscle biopsy: 34 | Sampling variable. The broad GEO tissue label is the same in both conditions. |
| Sex (`char:gender`) | Missing: 9 | Female: 12, male: 22 | Biological variable. Balance cannot be assessed because values are missing for all controls. |
| Age (`char:age`) | Missing: 9 | [0, 30): 2, [30, 45): 5, [45, 60): 14, [60, 120): 13 | Biological variable. Balance cannot be assessed because values are missing for all controls. |

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.
- The paper reports that the controls included six women and three men, with a mean age of 35 years and an age range of 19–56 years. It also describes how the controls were recruited and reports genetic confirmation for unaffected at-risk controls. These details are unavailable as individual-level fields in the extracted GEO sample table.
- The GEO series description identifies the control biopsies as quadriceps. The paper also describes the muscle sites sampled in the FSHD group, including quadriceps, gastrocnemius, tibialis anterior and hamstring. The per-sample GEO tissue field gives only the broad label `muscle biopsy`, so it cannot be used to adjust for the specific muscle sampled.

## FAIR score

Total: 23/30 (see `fair_score.md`). The two weakest criteria and why:

- R1 (0/2): I did not find an explicit licence or reuse terms for this dataset in the GEO record or the paper.

-R6 (1/2): GEO provides raw counts, normalized counts and FPKM files, but the paper does not clearly say which file and processing settings were used for each figure. This made it difficult to reproduce the figures exactly.


## Decisions I made

- I used GEO `title` to match the samples because it matched all 43 count columns, including `01-0022-1`. I left missing values blank in the audit. Since the controls were only in batches III and IV, I ran the differential expression analysis both with and without batch.
