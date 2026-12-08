# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
|GSE115650_all.soft.txt|NCBI GEO|13.5 MB|Sample metadata for the GSE115650 study, used to identify the 34 FSHD and 9 control samples|
|GSE115650_biopsy_genecounts.csv.gz|NCBI GEO|1.7 MB|Raw RNA-seq gene counts for the 43 muscle biopsy samples|
|gencode.v24.annotation.gtf.gz|GENCODE v24, via EMBL-EBI|38.7 MB|Human gene annotation used to map gene IDs to gene names|


## Sample table

Number of samples: 43
Condition groups and counts: 34 FSHD and 9 controls.

Variables available per sample (list the columns of `sample_table.csv`): gsm,title,geo_accession,status,submission_date,last_update_date,type,channel_count,source_name_ch1,organism_ch1,taxid_ch1,char:subject status,char:age,char:gender,char:path.score,char:inflam,char:active,char:stir,char:t1,char:fat.fraction,char:tissue,char:rnaseq.score,char:rnaseq.rank,char:sample_id,char:batch,growth_protocol_ch1,molecule_ch1,extract_protocol_ch1,data_processing,platform_id,contact_name,contact_email,contact_laboratory,contact_department,contact_institute,contact_address,contact_city,contact_state,contact_zip/postal_code,contact_country,instrument_model,library_selection,library_source,library_strategy,relation,supplementary_file_1,series_id,data_row_count,condition

Variables that have a value for one condition only (see `missing_values.csv`): char:age, char:gender, char:path.score, char:inflam, char:active, char:stir, char:t1, char:fat.fraction, char:rnaseq.score, char:rnaseq.rank


## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 

The count matrix has 43 sample columns and the sample table has 43 GEO records. Matching by title gave 43 exact matches, while char:sample_id gave 42. The count column 01-0022-1 matches the GEO title of the record whose char:sample_id is 01-0022. I used title for the Step 2 join and retained all 43 sample

## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.
[Age](../results/step1_audit/crosstab_age.csv)
[Batch](../results/step1_audit/crosstab_batch.csv)
[Gender](../results/step1_audit/crosstab_gender.csv)
[Instrument_model](../results/step1_audit/crosstab_instrument_model.csv)
[Tissue](../results/step1_audit/crosstab_tissue.csv)

| Variable | Sentence for the worksheet |
|---|---|
| **Batch** | Batch is a technical confounder because batches I and II contain only FSHD samples, while batches III and IV contain both conditions. |
| **Instrument model** | Instrument model is technical and identical across conditions: all 43 samples were sequenced on an Illumina HiSeq 2500. |
| **Tissue of sampling** | The recorded sampling variable is identical across conditions because all 43 entries say `muscle biopsy`, but the specific muscles sampled differed between groups according to the paper. |
| **Sex** | Sex is biological, and balance cannot be assessed from GEO because sex was recorded for all 34 FSHD samples and none of the controls. |
| **Age** | Age is biological, and balance cannot be assessed from GEO because age was recorded for all 34 FSHD samples and none of the controls. |

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

- The paper reports the controls’ age and sex at group level: their mean age was 35 years (range 19–56), and the group comprised six women and three men. My GEO audit found no individual age or sex values for the controls. 
- The paper also identifies the specific muscles sampled and describes how the controls were recruited: they were unaffected spouses or relatives of people with FSHD evaluated at the University of Rochester. The audited GEO tissue field only says muscle biopsy, and the sample metadata do not identify which controls were linked to which participants.

## FAIR score

Total: 24/30 (see `fair_score.md`). The two weakest criteria and why:
R6 was the weakest criterion because I could not identify which deposited expression matrix was used for Figure 3. Among the partially met criteria, I highlighted F3 because GEO links to the paper, but the paper prints the placeholder instead of the actual accession.

## Decisions I made

- I used GEO title to align the count matrix with the sample metadata because it matched all 43 sample columns. I flagged sequencing batch as a potential confounder because only batches III and IV contain both conditions. I did not treat the absence of age and sex in the GEO control records as evidence that the groups were balanced on those variables.
