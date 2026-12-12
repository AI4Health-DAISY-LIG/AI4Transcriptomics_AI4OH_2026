# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File                             | Size   | What it holds                  | Why I need it (or not)                   |
|----------------------------------|--------|--------------------------------|------------------------------------------|
| GSE115650_all.soft.txt           |13.5 MB |GEO metadata and sample records | To obtain sample information and metadata|
|----------------------------------|--------|--------------------------------|------------------------------------------|
|GSE115650_biopsy_genecounts.csv.gz|1.7 MB  |Raw gene counts                 |Main input for RNA-seq analysis           |
|----------------------------------|--------|--------------------------------|------------------------------------------|
|gencode.v24.annotation.gtf.gz     |38.7 MB |Gene annotation                 |To map gene identifiers to gene names     |
|----------------------------------|--------|--------------------------------|------------------------------------------|
|gene_names.csv                    |3.7 MB  |Gene names extracted from annotation|To identify genes in the count matrix |
|-----------------------------------------------------------------------------------------------------------------------|


## Sample table

Number of samples: 43
Condition groups and counts: 34 FSHD and 9 Control.
Variables available per sample (list the columns of `sample_table.csv`): 
gsm, title, geo_accession, status, submission_date, last_update_date, type, channel_count, source_name_ch1, organism_ch1, taxid_ch1, char:subject status, char:age, char:gender, char:path.score, char:inflam, char:active, char:stir, char:t1, char:fat.fraction, char:tissue, char:rnaseq.score, char:rnaseq.rank, char:sample_id, char:batch, growth_protocol_ch1, molecule_ch1, extract_protocol_ch1, data_processing, platform_id, contact_name, contact_email, contact_laboratory, contact_department, contact_institute, contact_address, contact_city, contact_state, contact_zip/postal_code, contact_country, instrument_model, library_selection, library_source, library_strategy, relation, supplementary_file_1, series_id, data_row_count, condition.

Variables that have a value for one condition only (see `missing_values.csv`): 

Age and gender are missing for all 9 Control samples. The variables path.score, inflam, and active are missing for 2 FSHD samples. The other listed variables are available for all samples.
## Do the counts match the sample table?

The count matrix contains 43 sample columns, matching the 43 GEO sample records. All 43 columns matched GEO records using the sample title. However, matching by `char:sample_id` matched only 42 samples.

The discrepancy concerns one sample: the count matrix contains `01-0022-1`, whereas the GEO metadata contains `01-0022`.

I kept all 43 samples because title-based matching was complete. I documented the sample ID discrepancy rather than modifying or excluding the sample without supporting evidence.

Evidence: `results/step1_audit/counts_header_check.txt`.

## Cross-tabulations: condition against the other variables



The cross-tabulations are available in `results/step1_audit/crosstabs.md` and the corresponding CSV files.

**Batch:** Batch is strongly unbalanced across conditions. Controls are present only in batches III (6) and IV (3), whereas FSHD samples are present in all four batches: I (5), II (5), III (16), and IV (8). Batch is a technical variable and a potential confounder.

**Gender:** Gender is available for all 34 FSHD samples (12 female and 22 male), but is missing for all 9 controls. Therefore, gender differences between conditions cannot be assessed or adjusted for using the deposited metadata.

**Age:** Age is available only for FSHD samples. The distribution is: 2 samples aged 0–30, 5 aged 30–45, 14 aged 45–60, and 13 aged 60–120. Age is missing for all 9 controls, so its effect cannot be assessed between conditions.

**Instrument:** All 43 samples were sequenced using an Illumina HiSeq 2500. This technical variable has no variation in the dataset and cannot explain differences between conditions.

**Tissue:** All 43 samples are recorded as muscle biopsies. This broad metadata category is balanced, but it does not establish that the same specific muscle was sampled in both conditions. Differences in the anatomical muscle sampled require examination of the paper and supplementary information.

## What the paper says about the samples and GEO does not


The paper provides several cohort and experimental details that are missing or incomplete in the GEO sample metadata.

 **Disease subtype:** The paper reports 34 FSHD1 and 2 FSHD2 subjects among the 36 recruited participants. The GEO metadata does not provide the FSHD genetic subtype for each sample.
 **Clinical severity:** The paper reports a mean Clinical Severity Score (CSS) of 5 (range 0–9), but CSS is not included in the GEO sample metadata.
 **Control demographics:** The paper describes the nine controls as six females and three males, with a mean age of 35 years (range 19–56). However, age and gender are missing for all nine controls in the GEO metadata. The paper also states that controls were unaffected spouses, parents or siblings of FSHD participants and were genetically confirmed as unaffected.
 **Muscle type:** The paper identifies the specific muscles biopsied: quadriceps, gastrocnemius, anterior tibialis and hamstring. GEO records the samples only as muscle biopsies, without providing this anatomical detail in the `char:tissue` field.
 **Recruitment information:** The paper states that 36 FSHD subjects were recruited, with 18 at each study site. This site-level information is not clearly available as a sample-level variable in GEO.
 **Clinical and experimental protocols:** The paper describes inclusion and exclusion criteria, MRI acquisition parameters, muscle biopsy procedures and histopathological scoring methods. These methodological details are not fully represented in the GEO sample metadata.

The paper also explains that three histopathological samples were inadequate for scoring and that RNA extraction and sequencing were unsuccessful for two subjects. This helps explain why the RNA-seq dataset contains 34 FSHD samples rather than all 36 recruited subjects.

These differences limit the amount of clinical and experimental context that can be recovered from GEO alone. The publication is therefore necessary to interpret the deposited data correctly.



## FAIR score



Total: 24/30 (see `fair_score.md`).

The two weakest criteria are:

 **R1 – Licence or usage terms:** No explicit dataset licence or specific usage terms were identified in the examined GEO series record.
 **R6 – File-to-figure mapping:** The supplementary files are described, but the GEO record does not explicitly identify which deposited file was used for each figure in the paper.

These limitations reduce the reusability and traceability of the dataset.

## Decisions I made
Kept all 43 samples because sample titles matched all GEO records.

Documented the discrepancy between sample IDs 01-0022-1 and 01-0022 rather than changing it without evidence.

Identified batch as a potential confounder because its distribution differs between FSHD and Control samples.

Documented missing demographic information for Control samples.

Completed the FAIR assessment after reviewing the GEO record, deposited files, publication and reproducibility limitations.