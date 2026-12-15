# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.


## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| series_record.txt | 4,453 bytes | GEO series record and associated metadata | To document the dataset source and processing information |
| sample_table.csv | 90,582 bytes | Metadata for the 43 samples | To inspect conditions and sample characteristics |
| missing_values.csv | 347 bytes | Metadata completeness by group | To identify missing values |
| crosstab_age.csv| 129 bytes | Age distribution by condition | To examine age distribution and missingness |
| crosstab_batch.csv| 82 bytes | Batch distribution by condition | To assess potential batch confounding |
| crosstab_gender.csv | 85 bytes | Gender distribution by condition | To examine gender distribution and missingness |
| crosstab_instrument_model.csv | 71 bytes | Instrument model by condition | To check whether sequencing instruments differ across groups |
| crosstab_tissue.csv | 65 bytes | Tissue by condition | To check tissue consistency |
| crosstabs.md | 1,613 bytes | Summary of cross-tabulations | To review the audit results in one place |
| counts_header_check.txt | 400 bytes | Comparison of count-matrix columns and GEO sample records | To check sample matching and document the sample ID discrepancy |
| .gitkeep | 0 bytes | Empty placeholder file | Not an analysis result; it keeps the directory present in version control |

| | | | |

## Sample table

Number of samples: 43 FSHD=34; Control=9
Condition groups and counts: FSHD=34; Control=9
Variables available per sample (list the columns of `sample_table.csv`): gsm,title,geo_accession,status,submission_date,last_update_date,type,channel_count,source_name_ch1,organism_ch1,taxid_ch1,char:subject status,char:age,char:gender,char:path.score,char:inflam,char:active,char:stir,char:t1,char:fat.fraction,char:tissue,char:rnaseq.score,char:rnaseq.rank,char:sample_id,char:batch,growth_protocol_ch1,molecule_ch1,extract_protocol_ch1,data_processing,platform_id,contact_name,contact_email,contact_laboratory,contact_department,contact_institute,contact_address,contact_city,contact_state,contact_zip/postal_code,contact_country,instrument_model,library_selection,library_source,library_strategy,relation,supplementary_file_1,series_id,data_row_count,condition

Variables that have a value for one condition only (see `missing_values.csv`): 
char:age, char:gender, char:path.score, char:inflam, char:active, char:stir, char:t1, char:fat.fraction,char:rnaseq.score,
char:rnaseq.rank. These variables miss the values (=0) for the control group, but have values for some/all FSHD samples

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 

This file contains 43 samples columns which match 43 GSM records in GEO.
All 43 columns match GEO records by title (with no unmatched records). But matching by [char:sample_id] shows only 42 matches- 01-0022-1 in this file does not match 01-0022 in GEO.
Since it is just the beginning of the work, it is better to keep everything as it is for now, but later - i will investigate this difference.

## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.


-Age = biological.According to the data, the control samples have 0 = not available. But it is available for FSHD samples. So, potentially relevant bio.confounder
-Batch = ubalanced across conditions = potential technical confounder
-Gender = potentially relevant biological confounder. Cannot be assessed from the given database as there are some values missing for controls
-Instrument model = balanced as samles are sequenced
-Tissue = balanced as samples are present as muscle biopsies

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

The paper provides additional information about the cohort that is missing from the GEO metadata:

- Control age and sex: the paper reports these characteristics, but they are missing from the GEO metadata for all 9 controls.
- FSHD subtype: the paper distinguishes between FSHD1 and FSHD2, but this information is not available in the GEO sample table.
- Clinical severity: the paper reports clinical severity scores, which are not included in the GEO metadata.
- Biopsy site: the paper specifies the muscle sampled, whereas GEO only describes the tissue as a muscle biopsy.
- Control recruitment and confirmation: the paper describes the relationship of controls to patients and how their unaffected status was confirmed; this information is not included in GEO.

These missing variables limit the clinical characterization of the samples using GEO metadata alone.

## FAIR score

Total: 23/30 (see `fair_score.md`). The two weakest criteria and why:
The two weakest criteria were **R1 (licence, score 0)** because no licence was identified, and **F2 (metadata richness, score 1)** because age and sex were missing for all 9 control samples.

## Decisions I made
- The sample counts and metadata for all 43 samples were checked.
- Identified a sample ID discrepancy: 01-0022-1 in the counts file against 01-0022 in the GEO metadata. Documented the discrepancy without modifying the data.
- Identified batch as a potential technical confounder as its distribution differs between control and FSHD samples.
- It was identified that age and sex cannot be compared between conditions using GEO metadata only as these values are missing for all controls.
