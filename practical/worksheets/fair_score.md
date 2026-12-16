# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GSE115650 and https://doi.org/10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | subject status, sample_id, age, gender, tissue and batch are available but age and sex are missing for all nine controls.|
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | GEO lists supplementary files and PubMed ID 30312408, but the PMC Methods still use the placeholder GSExxxxx.|
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | The public GEO record has accession GSE115650 and a linked publication, PubMed ID 30312408. |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | I do that |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2|GEO keeps published accession records when withdrawal is requested |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | | 	Counts, FPKM and normalised counts are available as CSV files.|
| I2  | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | Genome: hg38 Annotation: GENCODE version 24|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 2 | Condition and tissue labels are consistent across samples |
| R1 | A licence or usage terms are stated | 1 | GEO provides general usage terms, but no licence is stated.|
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | described, but some software versions missing or unclear |
| R3 | Raw counts are deposited, not only normalised values | 2 |GSE115650_biopsy_genecounts.csv.gz |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 | source_name_ch1 identifies FSHD groups and controls |
| R5 | The deposited files and the paper agree on the number of samples | 2 | 34 FSHD and 9 controls|
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | File contents are described, but GEO does not link each file to specific figures|
| **Total** | | 25/30 | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- Control ages, sex and individual muscle labels were missing, I can't adjust them.
- I chose to keep genes with at least 10 counts in nine samples and use padj < 0.05.
- I included sequencing batch in my models.
- I used log2(CPM + 1) instead of rlog and reused the GEO groups.
- I used all available pairs for correlations and kept all 43 samples.
- Some software versions were missing or unclear.