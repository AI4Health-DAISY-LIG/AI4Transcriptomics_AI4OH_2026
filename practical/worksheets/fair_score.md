# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|---|---|---:|---|
| F1 | The dataset has a persistent identifier | 2 | GEO accession GSE115650 and PubMed ID 30312408 in `results/step1_audit/series_record.txt`. |
| F2 | Sample metadata are rich | 1 | `sample_table.csv` contains condition, age, gender, tissue and batch, but age and gender are missing for all 9 controls. |
| F3 | The metadata point to the data files and paper | 2 | GEO series record lists supplementary files and PubMed ID 30312408. |
| F4 | The series is indexed and searchable | 2 | Public GEO record GSE115650 and linked PubMed record. |
| A1 | The files can be retrieved without a login | 2 | GEO series is public and supplementary files are publicly accessible. |
| A2 | The metadata stay available if files are withdrawn | 2 | The GEO series record and accession remain publicly accessible. |
| I1 | The data use an open, documented format | 2 | Gene counts and FPKM are provided as CSV files; annotation is available as GTF. |
| I2 | Gene identifiers follow a named reference | 2 | The `data_processing` field specifies GENCODE version 24. |
| I3 | The metadata use controlled vocabularies or consistent spelling | 1 | Condition labels are consistent, but tissue is recorded only as the broad category `muscle biopsy`. |
| R1 | A licence or usage terms are stated | 0 | No explicit dataset licence or specific usage terms were identified in the examined GEO series record. |
| R2 | The processing provenance is stated | 2 | The `data_processing` field specifies Trimmomatic, TopHat, Bowtie2, GENCODE v24 and `summarizeOverlap()`. |
| R3 | Raw counts are deposited | 2 | `GSE115650_biopsy_genecounts.csv.gz` is listed as a supplementary file. |
| R4 | The sample table lets you rebuild the groups compared in the paper | 2 | The metadata contain `condition`, `char:rnaseq.rank` and `char:rnaseq.score`. |
| R5 | The deposited files and paper agree on the number of samples | 2 | GEO and the paper report 34 FSHD RNA-seq samples and 9 controls. |
| R6 | A reader can tell which deposited file feeds which figure | 0 | The supplementary files are described, but an explicit file-to-figure mapping is not provided. |
| **Total** | | **24/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.



1. **Missing control demographics:** Age and gender are missing for all 9 control samples, preventing adjustment for these variables in the disease-versus-control comparison.

2. **Batch imbalance:** Batches I and II contain only FSHD samples, while controls are present only in batches III and IV. This prevents complete separation of batch effects from disease status.

3. **Incomplete tissue information:** GEO records all samples as muscle biopsies, but the specific anatomical muscle is not fully represented in the `char:tissue` field.

4. **Incomplete reproduction of the original preprocessing:** The GEO record describes the original RNA-seq pipeline, but this project starts from deposited gene counts rather than repeating the full raw-read processing and alignment steps.

5. **Expression transformation:** The paper uses an rlog-based expression approach for its biomarker score. I used log2(CPM + 1) as a practical alternative, so the score is not an exact reproduction of the original transformation.

6. **Software and model choices:** The original analysis uses the R/Bioconductor environment, whereas this project uses Python and PyDESeq2. Some modelling decisions, including batch adjustment and low-count filtering, therefore had to be specified for this reproduction.

-
