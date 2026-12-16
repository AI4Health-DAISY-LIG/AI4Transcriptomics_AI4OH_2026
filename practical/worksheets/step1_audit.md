# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| GSE115650_all.soft.txt | 13.52 MB | Dataset and sample metadata | To understand the dataset and identify the sample characteristics |
| GSE115650_biopsy_genecounts.csv.gz | 1.69 MB | Raw gene expression counts | To perform gene expression analysis |
| gencode.v24.annotation.gtf.gz | 38.71 MB | Gene annotations | To match Ensembl gene IDs with gene names and types |

## Sample table

Number of samples: 43
Condition groups and counts: 34 FSHD samples and 9 control samples.
Variables available per sample: sample ID, GEO accession, condition, age, gender, pathology score, inflammation, active pathology, STIR rating, T1 rating, fat fraction, tissue, RNA-seq score, RNA-seq rank, batch, instrument model, sequencing protocols and other GEO metadata. 
The following variables are only available for FSHD samples: age, gender, pathology score, inflammation, active pathology, STIR, T1, fat fraction, RNA-seq score and RNA-seq rank. These values are missing for all 9 control samples (see `missing_values.csv`)

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: 
I found 43 samples in both the counts file and the GEO metadata. When using the sample_id column, only 42 samples matched because one sample was named 01-0022-1 in the counts file and 01-0022 in the metadata. I decided to use the title column because it matches all 43 samples

## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.

- [Batch](../results/step1_audit/crosstab_batch.csv): This is a technical variable. Batches I and II only contain FSHD samples, so the batch is a potential confounder.

- [Instrument model](../results/step1_audit/crosstab_instrument_model.csv): This is a technical variable. All samples were sequenced using the same instrument (Illumina HiSeq 2500).

- [Tissue](../results/step1_audit/crosstab_tissue.csv): This is a technical variable. All samples are described as muscle biopsies in GEO.

However, GEO does not specify the exact muscle sampled, so I cannot confirm that this variable is balanced between the two groups.

- [Gender](../results/step1_audit/crosstab_gender.csv): This is a biological variable. There are 12 females and 22 males in the FSHD group, but gender is missing for all controls.

- [Age](../results/step1_audit/crosstab_age.csv): This is a biological variable. Age is available for FSHD samples but missing for all controls, so I cannot check if age is balanced between the two groups.

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

- The paper explains that all control biopsies were taken from the quadriceps, while FSHD biopsies were taken from different muscles. In GEO, all samples are described as muscle biopsies, but the exact muscle is not specified. Age and gender are also missing for the control samples. These missing details make it difficult to compare the two groups and to adjust for other factors that may influence gene expression.

## FAIR score

Total: 25/30 (see [fair_score.md](fair_score.md)).

The two weakest criteria and why:
- F2: Age and sex are missing for the control samples, so I could not include these variables in my analysis.
- R2: Some software versions and processing details are missing or unclear, which makes it difficult to reproduce the authors' results exactly.

## Decisions I made
- I will first explore the GSE115650 dataset and its associated metadata.
- I will check the consistency between the sample table and the gene expression counts before starting the analysis.
- I will investigate potential confounding variables before performing differential expression analysis.
- I chose the title column to match the counts with the metadata because it matched all 43 samples.
- I kept all 43 samples because I found no reason to remove any of them at this stage.
- I identified the batch as a potential confounding factor.
- I decided not to use age and sex in the statistical analysis because these values are missing for the control samples.
- I gave the dataset a FAIR score of 25/30 based on the available information.
