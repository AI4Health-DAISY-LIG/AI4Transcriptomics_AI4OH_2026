# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File                   | Size    | What it holds              | Why I need it (or not) |
|------------------------|----------|---------------------------|------------------------|
| GSE115650_all.soft.txt | 13.5 MB | Study and sample information| Groups and sample characteristics|
| GSE115650_biopsy_genecounts.csv.gz | 1.7 MB | Raw gene counts | Input for the analysis
| gencode.v24.annotation.gtf.gz | 38.7 MB | Gene annotation | Match gene IDs to gene symbols


## Sample table

Number of samples: 43
Condition groups and counts: 34 FSHD samples and 9 controls
Variables available per sample (list the columns of `sample_table.csv`):Sample IDs, condition, batch, instrument, tissue, age, sex, MRI, pathology, RNA-seq measures
Variables that have a value for one condition only (see `missing_values.csv`): Age, sex, MRI, pathology and RNA-seq measures are available only for FSHD samples.

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: All 43 samples match using title. One ID differs in char:sample_id. To keep all sample, we will use title.

## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.

Batch (technical): unbalanced, with only FSHD samples in batches I and II; a potential confounder.
Instrument (technical): identical in both groups.
Tissue (technical): quadriceps in controls and various muscles in FSHD, a potential confounder.
Sex and Age (biological): missing for all controls; balance cannot be assessed.

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

- Control demographics; FSHD subtype; Clinical severity of FSHD; Biopsy site of FSHD sample ; family relationships between controls and FSHD patients.

## FAIR score

Total: 27/30 (see `fair_score.md`). The two weakest criteria and why:
Age and sex are missing for all control (F2) ; Figure labels differ between the paper and the code (R6)

## Decisions I made
Based on the audit, I decided to compare models with and without batch; omit age and sex from FSHD-control models and analyse MRI/pathology in FSHD samples.