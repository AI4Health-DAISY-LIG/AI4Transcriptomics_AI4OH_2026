# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
|  gencode.v24.annotation.gtf.gz | 36.9 Mo | 	GENCODE v24 annotation | Counts carry gene IDs only, gives the symbols IDs, gene names and biotypes |
|  GSE115650_all.soft.txt | 12.8 Mo | GEO series record soft format metadata | Gives samples informations (condition, batch, MRI, pathology, score and group variables) |
|  GSE115650_biopsy_genecounts.csv.gz | 1.61 Mo | 	Raw gene counts of 43 samples | diifferential expresson analysis |

## Sample table

Number of samples: 43
Condition groups and counts: 
Variables available per sample (list the columns of `sample_table.csv`): 
gsm	title	geo_accession	status	submission_date	last_update_date	type	channel_count	source_name_ch1	organism_ch1	taxid_ch1	char:subject status	char:age	char:gender	char:path.score	char:inflam	char:active	char:stir	char:t1	char:fat.fraction	char:tissue	char:rnaseq.score	char:rnaseq.rank	char:sample_id	char:batch	growth_protocol_ch1	molecule_ch1	extract_protocol_ch1	data_processing	platform_id	contact_name	contact_email	contact_laboratory	contact_department	contact_institute	contact_address	contact_city	contact_state	contact_zip/postal_code	contact_country	instrument_model	library_selection	library_source	library_strategy	relation	supplementary_file_1	series_id	data_row_count	condition


Variables that have a value for one condition only (see `missing_values.csv`): 
    Control	FSHD	n_samples_total
char:subject status	9	34	43
char:age	0	34	43
char:gender	0	34	43
char:path.score	0	32	43
char:inflam	0	32	43
char:active	0	32	43
char:stir	0	34	43
char:t1	0	34	43
char:fat.fraction	0	34	43
char:tissue	9	34	43
char:rnaseq.score	0	34	43
char:rnaseq.rank	0	34	43
char:sample_id	9	34	43
char:batch	9	34	43

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 
columns in counts file: 43
GSM records in GEO: 43
[title] columns matched: 43
[title] columns without a GEO record: 
[title] GEO records without a column: 
[char:sample_id] columns matched: 42
[char:sample_id] columns without a GEO record: 01-0022-1
[char:sample_id] GEO records without a column: 01-0022
first columns: 01-0021, 01-0022-1, 01-0023, 01-0024, 01-0025, 01-0026, 01-0027, 01-0029

I assumed that 01-0022 and 01-0022-1 is the same sample


## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.

# Cross-tabulations: condition against sample variables

## char:batch : technical , it is not balanced because batches I and II only contain FSHD no control. The controls sit in batches III and IV -> Partial confounder -> the condition effect can only be estimated inside batches III and IV. 

| condition   |   I |   II |   III |   IV |   All |
|:------------|----:|-----:|------:|-----:|------:|
| Control     |   0 |    0 |     6 |    3 |     9 |
| FSHD        |   5 |    5 |    16 |    8 |    34 |
| All         |   5 |    5 |    22 |   11 |    43 |

## instrument_model, technical, constant so no confounding and nothing to adjust 

| condition   |   Illumina HiSeq 2500 |   All |
|:------------|----------------------:|------:|
| Control     |                     9 |     9 |
| FSHD        |                    34 |    34 |
| All         |                    43 |    43 |

## char:tissue, technical, constant 

| condition   |   muscle biopsy |   All |
|:------------|----------------:|------:|
| Control     |               9 |     9 |
| FSHD        |              34 |    34 |
| All         |              43 |    43 |

## char:gender, biological, missing for control so not testable 

| condition   |   female |   male |   missing |   All |
|:------------|---------:|-------:|----------:|------:|
| Control     |        0 |      0 |         9 |     9 |
| FSHD        |       12 |     22 |         0 |    34 |
| All         |       12 |     22 |         9 |    43 |

## char:age, biological, missing for control so not testable 

| condition   |   [0, 30) |   [30, 45) |   [45, 60) |   [60, 120) |   missing |   All |
|:------------|----------:|-----------:|-----------:|------------:|----------:|------:|
| Control     |         0 |          0 |          0 |           0 |         9 |     9 |
| FSHD        |         2 |          5 |         14 |          13 |         0 |    34 |
| All         |         2 |          5 |         14 |          13 |         9 |    43 |


## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

-
For the 34 FSHD RNA-seq samples, the publication reports quadriceps 6, gastrocnemius 14, tibialis anterior 13, hamstring 1, and quadriceps for all 9 controls (per subject in Supplementary Table S1). All 43 samples are labeled "muscle biopsy" by GEO. 
Age and sex of controls: the study only provides a summary of six females and three males, with a mean age of 35 (range 19–56). GEO has no control over age or sex.
Origin of controls: genetically verified unaffected spouses, parents, or siblings of FSHD subjects who were assessed at the University of Rochester. Not present in GEO.
Each patient in Supplementary Table S1 has a genotype of 34 FSHD1 and 2 FSHD2. GEO merely provides the totals.

## FAIR score

Total: 19/30 (see `fair_score.md`). The two weakest criteria and why: R1 (no licence or usage terms in the series record) and F2 (no control for age and sex, missing data for batch).

## Decisions I made

-
Kept all 43 samples and joined counts to metadata on title, with an assertion that fails if a sample is lost.
Treated batch as technical and as a partial confounder (controls only in III and IV); gender and age as biological but unusable, since they are missing for all controls.