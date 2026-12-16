# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | geo accession : GSE115650, pubmed id : 30312408, DOI : https://doi.org/10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | Condition, batch and tissue is avaible but sex, age and other information are missing for all nine controls (missing_values.csv) |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | supplementary_file and Pudmed ID but the paper cite GSExxxxx for the GEO and not the name. Also the github link no longer works |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | The Pubmed ID is linked to the article and the GEO has accession GSE115650.  |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | The script retrieves the files with HTTPS requests from NCBI. No login required |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | GEO retains series fdcords. Avalable publicly since 4 september 2018, last update 27 Mars 2019 |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 |files are csv and Txt. There is one R object. |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 1 | 	GENCODE v24 IDs (named in the paper, not in the GEO record) |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | Condition labels consistent ("Control", "Facioscapulohumeral muscular dystrophy (FSHD)"). there is one sample name inconsistence between title and sample_id (01-0022-1 and 01-0022) |
| R1 | A licence or usage terms are stated | 0 | No licence apart GEO's general usage terms |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 2 | Data processing with :  genome hg38 using Tophat-2.1.0/Bowtie2-2.2, GENCODE v24, summarizeOverlaps IntersectionStrict |
| R3 | Raw counts are deposited, not only normalised values | 2 | GSE115650_biopsy_genecounts.csv.gz (raw counts, used with PyDESeq2) |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 |  FSHD groups and controls are identified by source_name_ch1 |
| R5 | The deposited files and the paper agree on the number of samples | 1 | 43 samples with 34 FSHD and 9 controls but there is a name differ between count file and sample table (01-0022-1 and 01-0022) |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 0 | The fgures don't associate with files  |
| **Total** | | **21/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

-
One sample name differs between the count file and the sample table (01-0022-1 vs 01-0022); I assumed they are the same biopsy.


  there is some missing information like transformation and filter for the PCA analysis. 

  Controls lack age and sex, and GEO does not say which muscle each FSHD biopsy came from, so these cannot be adjusted for.

  Batch I and II contain FSHD biopsies only. So it is better to use batch III and IV as covariates because the proportiion of control and FSHD groups are better. 

  We code in python not R, using not the same tools and packages, so reproducibility may not be 100%. 