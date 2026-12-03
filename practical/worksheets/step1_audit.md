# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| GSE115650_all.soft.txt | 13.5 MB | GEO study and sample metadata | To identify samples, disease status, sequencing batches and available clinical variables. |
| GSE115650_biopsy_genecounts.csv.gz | 1.7 MB | Raw RNA-seq gene expression counts for 43 muscle biopsy samples | Required for quality control, PCA, differential expression and biomarker analysis. |
| gencode.v24.annotation.gtf.gz | 38.7 MB | Human gene annotation from GENCODE release 24 | To map gene identifiers to gene names and support biological interpretation. |

## Sample table

Number of samples: 43 muscle biopsy samples.

Condition groups and counts: 34 FSHD samples and 9 control samples.

Variables available per sample (list the columns of `sample_table.csv`):

The sample table contains 49 columns:

- Sample identification and administrative metadata: `gsm`, `title`, `geo_accession`, `status`, `submission_date`, `last_update_date`, `type`, `channel_count`.
- Biological source: `source_name_ch1`, `organism_ch1`, `taxid_ch1`.
- Clinical and sample characteristics: `char:subject status`, `char:age`, `char:gender`, `char:path.score`, `char:inflam`, `char:active`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:tissue`, `char:rnaseq.score`, `char:rnaseq.rank`, `char:sample_id`, `char:batch`.
- Experimental protocols and platform: `growth_protocol_ch1`, `molecule_ch1`, `extract_protocol_ch1`, `data_processing`, `platform_id`.
- Contact metadata: `contact_name`, `contact_email`, `contact_laboratory`, `contact_department`, `contact_institute`, `contact_address`, `contact_city`, `contact_state`, `contact_zip/postal_code`, `contact_country`.
- Sequencing and dataset metadata: `instrument_model`, `library_selection`, `library_source`, `library_strategy`, `relation`, `supplementary_file_1`, `series_id`, `data_row_count`.
- Derived disease classification: `condition`.

Source: [sample_table.csv](../results/step1_audit/sample_table.csv).

Variables that have a value for one condition only (see `missing_values.csv`):

The following 10 variables are available exclusively for FSHD samples and are missing for all 9 controls:

- `char:age`: 34/34 FSHD samples.
- `char:gender`: 34/34 FSHD samples.
- `char:path.score`: 32/34 FSHD samples.
- `char:inflam`: 32/34 FSHD samples.
- `char:active`: 32/34 FSHD samples.
- `char:stir`: 34/34 FSHD samples.
- `char:t1`: 34/34 FSHD samples.
- `char:fat.fraction`: 34/34 FSHD samples.
- `char:rnaseq.score`: 34/34 FSHD samples.
- `char:rnaseq.rank`: 34/34 FSHD samples.

Subject status, tissue, sample ID and batch are available for all 43 samples. The absence of age and gender metadata for controls limits adjustment for these potential biological confounders in the full FSHD-versus-control comparison.

Source: [missing_values.csv](../results/step1_audit/missing_values.csv).

## Do the counts match the sample table?

The counts file contains 43 sample columns, and the GEO record contains 43 GSM sample records.

Matching using the GEO `title` field identifies all 43 samples, with no unmatched count columns or GEO records.

Matching using `char:sample_id` identifies only 42 of the 43 samples. The counts column `01-0022-1` differs from the metadata identifier `01-0022`.

Decision: I will use the GEO `title` field to match the count matrix with the sample metadata because it provides a complete match for all 43 samples. I will retain all samples at this stage without manually modifying their identifiers and verify identifier uniqueness and sample ordering before downstream analyses.

This approach avoids unnecessary sample exclusion and reduces the risk of incorrect assignment of sample metadata.

Source: [counts_header_check.txt](../results/step1_audit/counts_header_check.txt). 

## Cross-tabulations: condition against the other variables

| Variable | Type | Balance and interpretation |
|----------|------|----------------------------|
| Batch | Technical | Unbalanced: batches I and II contain 5 FSHD samples each and no controls, whereas batch III contains 16 FSHD samples and 6 controls, and batch IV contains 8 FSHD samples and 3 controls. Batch is a potential technical confounder. |
| Instrument model | Technical | Consistent across conditions: all 43 samples were sequenced using the Illumina HiSeq 2500 instrument model. No variation in the recorded instrument model was identified. |
| Tissue | Technical (sampling) | Consistent across conditions: all 43 samples are recorded as muscle biopsies. However, this broad tissue category does not establish identical anatomical sampling sites. |
| Gender | Biological | Balance cannot be assessed: the FSHD group contains 12 females and 22 males, while gender metadata are missing for all 9 controls. |
| Age | Biological | Balance cannot be assessed: age is available for all 34 FSHD samples but missing for all 9 controls. |

### Supporting cross-tabulation tables

- [Batch](../results/step1_audit/crosstab_batch.csv)
- [Instrument model](../results/step1_audit/crosstab_instrument_model.csv)
- [Tissue](../results/step1_audit/crosstab_tissue.csv)
- [Gender](../results/step1_audit/crosstab_gender.csv)
- [Age](../results/step1_audit/crosstab_age.csv)

### Implications for downstream analysis

Batch is a potential technical confounder because its distribution differs between FSHD and control samples. I will compare a condition-only model (`~ condition`) with a batch-adjusted model (`~ batch + condition`) during differential expression analysis.

An additional sensitivity analysis restricted to batches III and IV could help assess the robustness of the estimated disease-associated expression differences.

Age and gender are potential biological confounders, but their missing values in the control group prevent direct adjustment using the available metadata for the full cohort. This limitation will be considered when interpreting the results.
## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

-

## FAIR score

Total: /30 (see `fair_score.md`). The two weakest criteria and why:

## Decisions I made

-
