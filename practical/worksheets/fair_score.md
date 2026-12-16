# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) |2 | GEO accession GSE115650 and paper DOI 10.1093/hmg/ddy364|
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1| char:age and char:gender are missing for all 9 controls|
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession |1 |the GEO accession number is not mentioned in the paper and the GitHub link doesn't work. |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2| The dataset is searchable on GEO and linked to PubMed|
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login |2 | Files can be downloaded by HTTPS without login.|
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) |2 |GEO metadata are public|
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) |2 |Counts are in CSV.gz format |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) |2 |data_processing reports genome build hg38 and GENCODE v24. |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue |1 |char:subject status and char:tissue use consistent labels, but tissue information is not very detailed. |
| R1 | A licence or usage terms are stated |0 |I did not find a specific licence for data reuse |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions |1 |	data_processing gives the main tools and versions, but not all analysis parameters. |
| R3 | Raw counts are deposited, not only normalised values |2 |Raw counts are available in GSE115650_biopsy_genecounts.csv.gz |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing |2 |char:rnaseq.rank gives the four FSHD groups |
| R5 | The deposited files and the paper agree on the number of samples |2 | 34 FSHD and 9 controls in both GEO and the paper|
| R6 | A reader can tell which deposited file feeds which figure of the paper |1 |The paper describes the RNA-seq analyses, but it is not always clear how each figure was generated |
| **Total** | 23| **/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- The exact gene filtering threshold was not specified
- The PCA parameters were not fully described
- Some metadata are missing for controls( age and sex)
- The differential expression model with the covariates used were not specified

