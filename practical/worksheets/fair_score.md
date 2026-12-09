# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) |2 |GEO series accession GSE115650 and the paper DOI https://doi.org/10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample |1 |sample_table.csv showed that condition and tissue are available, but age and sex are missing for controls|
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession |2 | GEO series record links the files and publication; the paper identifies the GEO accession|
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2| GSE115650 is searchable in GEO and linked to the publication|
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2|GEO provides public open access |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) |1 | Not really sure - https://doi.org/10.1093/bib/bbaf560 this study reported GEO records for which metadata were no longer available after deletion |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2|sample_table.csv and the count matrix use tabular formats |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2| Genome_build: hg38 GENCODE, version 24. The GENCODE v24 reference is associated with the GRCh38 genome assembly|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue |1| sample_table.csv uses condition labels (control, FSHD) and tissue descriptions, however the information abut the controlled vocabularies is not cofirmed|
| R1 | A licence or usage terms are stated |0 | was not noticed|
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions |2 | GEO sample metadata specify Trimmomatic 0.32, TopHat 2.1.0/Bowtie2 2.2.6, genome build hg38, GENCODE v24, and summarizeOverlaps() with IntersectionStrict mode.|
| R3 | Raw counts are deposited, not only normalised values | 2|The practical downloads a gene count matrix for analysis |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1| The condition column identifies Control and FSHD, but some clinical information and sample-level details are missing|
| R5 | The deposited files and the paper agree on the number of samples |2 |43 columns are identified in GEO. The audit matched 43 count-matrix columns to GEO records by title, although one sample ID differed (`01-0022-1` versus `01-0022`). |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1| The paper describes RNA-seq analyses and GEO provides processed gene-count files, but a direct mapping between deposited files and individual figures is not explicitly established in the sources checked.|
| **Total** | | **23/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- Age and sex are missing for all 9 control samples in the GEO metadata, preventing comparisons or covariate adjustment involving these variables using the deposited metadata alone.

- Batch distribution differs between Control and FSHD samples. Batch may therefore be confounded with condition and needs to be considered when interpreting differential expression results.

- The counts file contains sample ID `01-0022-1`, whereas the GEO metadata contain `01-0022`. This discrepancy needs to be resolved before relying on sample-ID-based matching, although the sample titles matched in the audit.

- The processing metadata identify genome build hg38, GENCODE v24, Trimmomatic 0.32, TopHat 2.1.0, Bowtie2 2.2.6, and the `summarizeOverlaps()` counting method. The complete analysis workflow and software configuration still need to be checked against the paper and available scripts.

- The exact sample-exclusion criteria, handling of missing data, and covariate-adjustment strategy need to be verified against the paper and analysis scripts before reproducing the differential expression results.
