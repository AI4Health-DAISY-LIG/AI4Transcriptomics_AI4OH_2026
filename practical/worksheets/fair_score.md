# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GEO accession: GSE115650. Paper DOI: 10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | Age and sex are missing for all 9 control samples. See missing_values.csv |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | GEO provides links to the data files and the paper, but the RNA-Seq analysis section of the paper mentions GSExxxxx instead of GSE115650 |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | The dataset is available on GEO and linked to PubMed (PMID: 30312408) |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | I downloaded the GEO files without creating an account or logging in |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | According to the GEO FAQ, published accession records are kept even when the data are withdrawn |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | The gene counts are available in CSV format, which can be used with Python and R |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | GEO specifies the genome build hg38 and GENCODE version 24 in the data_processing field|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 2 | The condition and tissue labels are consistent across all 43 samples |
| R1 | A licence or usage terms are stated | 1 | GEO allows data reuse, but I did not find a specific licence for this dataset|
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | GEO describes the alignment and counting methods, but not all software versions are specified|
| R3 | Raw counts are deposited, not only normalised values | 2 | Raw counts are available in GSE115650_biopsy_genecounts.csv.gz |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 | The condition and rnaseq.rank variables allow me to identify the controls and the four FSHD groups |
| R5 | The deposited files and the paper agree on the number of samples | 2 | Both contain 43 samples: 34 FSHD and 9 controls |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | The data files are available, but their exact relationship with each figure is not clearly described |
| **Total** | | **25/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- Age and sex are missing for the control samples, so I could not include these variables in my analysis.
- The exact filtering threshold and the statistical design used by the authors could not be confirmed.
- The link between the deposited files and each figure of the paper is not clearly described.
- Some software versions are missing, which makes it difficult to reproduce the same analysis.
