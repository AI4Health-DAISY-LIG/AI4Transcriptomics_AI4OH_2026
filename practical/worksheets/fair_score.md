# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GEO accession: GSE115650. Paper DOI: 10.1093/hmg/ddy364|
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | Age and sex are missing for nine controls |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 2 | GEO links to the data files and the paper |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | the dataset is available in GEO and linked with publication in PubMED|
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | Data files can be downloaded from GEO |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | published accession records are retained in GEO|
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | records are available in CSV format|
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | Gene identifiers are based on the hg38 genome assembly and GENCODE v24 annotation|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 2 | vocabularies are consistent |
| R1 | A licence or usage terms are stated | 2 | GEO Disclaimer provides general terms for data use |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 2 | The authors report Trimmomatic 0.32, Bowtie2 2.2.6, hg38, GENCODE v24 and the gene-counting method. |
| R3 | Raw counts are deposited, not only normalised values | 2 | Raw gene counts are available in GSE115650 |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 | Condition and rnaseq.rank allow the original comparison groups to be reconstructed|
| R5 | The deposited files and the paper agree on the number of samples | 2 | Both the paper and GEO report 43 RNA-seq samples |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | The data files are described, but their exact connection to each figure is unclear |
| **Total** | | 28/30 | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

The author used DEseq2 for differential analysis, i used pydeseq with batch inclduing because DEseq can't be implentmented.
The gene filtering thresholds are different with published one's.

