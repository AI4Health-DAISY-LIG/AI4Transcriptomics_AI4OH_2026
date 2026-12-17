# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `GSE115650_all.soft.txt` | 13,528,966 bytes (12.90 MiB / 13.53 MB) | GEO series and sample metadata (`!Series_*` and 43 GSM records for GSE115650) | Needed to build `sample_table.csv` and audit sample metadata |
| `GSE115650_biopsy_genecounts.csv.gz` | 1,691,573 bytes (1.61 MiB / 1.69 MB) | Raw RNA-Seq gene count matrix (27,506 genes x 43 samples) | Needed for QC, PCA, PyDESeq2 differential expression, and biomarker score |
| `gencode.v24.annotation.gtf.gz` | 38,708,036 bytes (36.91 MiB / 38.71 MB) | GENCODE v24 gene annotation | Needed to map Ensembl gene IDs to gene symbols and types (`data/processed/gene_names.csv`) |


## Sample table

Number of samples: 42
Condition groups and counts: Control = 9, FSHD = 34 (split in `source_name_ch1` as `Group1_Control` = 9, `Group1_FSHD` = 10, `Group2_FSHD` = 5, `Group3_FSHD` = 13, `Group4_FSHD` = 6).
Variables available per sample (list the columns of `sample_table.csv`): (49 columns of `sample_table.csv`):** `gsm`, `title`, `geo_accession`, `status`, `submission_date`, `last_update_date`, `type`, `channel_count`, `source_name_ch1`, `organism_ch1`, `taxid_ch1`, `char:subject status`, `char:age`, `char:gender`, `char:path.score`, `char:inflam`, `char:active`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:tissue`, `char:rnaseq.score`, `char:rnaseq.rank`, `char:sample_id`, `char:batch`, `growth_protocol_ch1`, `molecule_ch1`, `extract_protocol_ch1`, `data_processing`, `platform_id`, `contact_name`, `contact_email`, `contact_laboratory`, `contact_department`, `contact_institute`, `contact_address`, `contact_city`, `contact_state`, `contact_zip/postal_code`, `contact_country`, `instrument_model`, `library_selection`, `library_source`, `library_strategy`, `relation`, `supplementary_file_1`, `series_id`, `data_row_count`, `condition`.

Variables that have a value for one condition only (see `missing_values.csv`): 
- FSHD = 34/34, Control = 0/9: `char:age`, `char:gender`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:rnaseq.score`, `char:rnaseq.rank`.
  - FSHD = 32/34, Control = 0/9: `char:path.score`, `char:inflam`, `char:active` (missing in FSHD samples `32-0011` [`GSM3186698`] and `32-0016` [`GSM3186709`]).
  - Present in all 43/43 samples: `char:subject status`, `char:tissue`, `char:sample_id`, `char:batch`.

## Do the counts match the sample table?
`results/step1_audit/counts_header_check.txt` shows 43 columns in the counts file and 43 GSM records in GEO:
- Joining on `title` matches **43/43** samples (0 unmatched columns, 0 unmatched GEO records).
- Joining on `char:sample_id` matches only **42/43** samples: count column `01-0022-1` has no matching `char:sample_id`, and GEO record `char:sample_id = 01-0022` (`GSM3186680`) has no matching count column.



What `counts_header_check.txt` shows, and what you decided: In `scripts/step2_qc_exploration.py` (`load_counts()`), switch the join key from `char:sample_id` to `title` so that all 43 samples are retained (including `01-0022-1`, which also appears as `01-0022-1` in Figures 1 and 3 of Wang et al., 2019) instead of silently dropping one FSHD biopsy.

## Cross-tabulations: condition against the other variables
### `char:batch` (`results/step1_audit/crosstab_batch.csv`)
| condition | I | II | III | IV | All |
|-----------|---|----|-----|----|-----|
| Control   | 0 | 0  | 6   | 3  | 9   |
| FSHD      | 5 | 5  | 16  | 8  | 34  |
| All       | 5 | 5  | 22  | 11 | 43  |
Technical variable, **unbalanced across conditions (partial confounder)**: batches I (4 `Group4_FSHD`, 1 `Group3_FSHD`) and II (2 `Group1_FSHD`, 1 `Group2_FSHD`, 2 `Group3_FSHD`) contain no controls, whereas batches III and IV contain both conditions (allowing `~ batch + condition` to be fitted, though batches I–II have no matched controls).

### `instrument_model` (`results/step1_audit/crosstab_instrument_model.csv`)
| condition | Illumina HiSeq 2500 | All |
|-----------|---------------------|-----|
| Control   | 9                   | 9   |
| FSHD      | 34                  | 34  |
| All       | 43                  | 43  |
Technical variable, **balanced (constant)** across all 43 samples, so it is not a confounder.

### `char:tissue` (`results/step1_audit/crosstab_tissue.csv`)
| condition | muscle biopsy | All |
|-----------|---------------|-----|
| Control   | 9             | 9   |
| FSHD      | 34            | 34  |
| All       | 43            | 43  |
Technical/sampling variable, **balanced (constant)** as encoded in GEO (`muscle biopsy` for all 43 samples), **but** it hides a real anatomical muscle-type confounder described only in the paper (see below).


### `char:gender` (`results/step1_audit/crosstab_gender.csv`)
| condition | female | male | missing | All |
|-----------|--------|------|---------|-----|
| Control   | 0      | 0    | 9       | 9   |
| FSHD      | 12     | 22   | 0       | 34  |
| All       | 12     | 22   | 9       | 43  |

Biological variable, **cannot be assessed for balance or adjusted for** from GEO because all 9 controls are missing.


### `char:age` (`results/step1_audit/crosstab_age.csv`)
| condition | [0, 30) | [30, 45) | [45, 60) | [60, 120) | missing | All |
|-----------|---------|----------|----------|-----------|---------|-----|
| Control   | 0       | 0        | 0        | 0         | 9       | 9   |
| FSHD      | 2       | 5        | 14       | 13        | 0       | 34  |
| All       | 2       | 5        | 14       | 13        | 9       | 43  |

Biological variable, **cannot be adjusted for from GEO** because age is missing for all 9 controls; based on the paper, controls are substantially younger than FSHD patients, making age a likely biological confounder.




Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

- **Control sex:** 6 females and 3 males (Results, Study cohort, p. 477); missing in GEO `char:gender`.
- **Control age:** mean age 35 years, range 19–56 (Results, Study cohort, p. 477), vs. mean 54 years (range 20–75) in the 36 FSHD subjects; missing in GEO `char:age`.
- **Specific muscle biopsied (per sample):** GEO `overall_design` mentions that the 9 controls are *quadriceps* biopsies in free text, but `char:tissue` says only `muscle biopsy` for all 43 samples. The per-sample muscle identity of the 34 FSHD biopsies — quadriceps (6), gastrocnemius (14), anterior tibialis (13), and hamstring (1) (Results, p. 478) — is absent from GEO.
- **Genotype and relatedness:** 34 FSHD1 and 2 FSHD2 patients in the recruited cohort (noted only as a cohort summary in GEO `overall_design`, not per sample); controls are genetically confirmed unaffected spouses, parents, or siblings of FSHD individuals (Results, p. 477).
- **Clinical Severity Score (CSS):** mean 5 (range 0–9) in the recruited cohort (Results, p. 477); absent from GEO.
- **Recruitment site and biopsy needle:** University of Washington / Seattle (18 subjects, regular Bergstrom needle) vs. University of Rochester (18 subjects, UCH modified Bergstrom needle) (Materials and Methods, pp. 483–484); absent per sample in GEO.
- **Reason for 34 instead of 36 FSHD RNA-Seq samples (and 32 instead of 34 pathology scores):** RNA extraction/sequencing failed in 2 subjects and histopathology was inadequate in 3 of the 36 subjects (Results, Study cohort, p. 477); `32-0011` and `32-0016` lack pathology scores in GEO.
- **GEO accession in the paper:** Materials and Methods (p. 484) prints the placeholder `GSExxxxx` instead of `GSE115650`.

## FAIR score

Total: **19/30** (see `fair_score.md`). The two weakest criteria and why:
- **R1 (0/2):** no licence or data-usage terms are stated anywhere in `series_record.txt`, and the paper header states copyright "All rights reserved" (Oxford University Press).
- **R6 (0/2):** neither GEO nor the paper provides a mapping/manifest explaining which deposited file (`biopsy_genecounts.csv.gz`, `biosy_normalized_genecounts.csv.gz`, `biopsy_FPKM.csv.gz`, or `biopsy.dds.rda.gz`) feeds each figure or table.

## Decisions I made

- Decided to switch the join key in `scripts/step2_qc_exploration.py` from `char:sample_id` to `title` so that sample `01-0022-1` is kept (43/43 samples aligned).
- Retained `char:batch` in processed metadata to test both `~ condition` and `~ batch + condition` in Step 3, since batches I–II contain only FSHD samples while batches III–IV mix both conditions.
- Excluded `char:gender` and `char:age` as candidate model covariates because they are missing for all 9 controls in GEO.
- Used GENCODE v24 (`gencode.v24.annotation.gtf.gz`) to match the annotation version stated in the paper's Methods (p. 484).