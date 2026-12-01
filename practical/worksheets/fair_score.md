# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | Both the GEO data series and the DOI are available and working |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | Missing informations for the control group (char:age, char:gender) |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | The PMID is present from GEO but from the articles we can't access the GEO series (GSExxxxx) |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | Both the GEO data series and the DOI are available and working |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | The files are Open-acces without any login |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | Yes because GEO preserve the research traceability |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | We have .csv and .txt files (GSE115650_biopsy_genecounts.csv.gz / GSE115650_all.soft.txt) |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | Genome build "...Subsequently, the preprocessed reads were aligned to genome build hg38 using Tophat-21.0/Bowtie2- 2.2.6." and annotations "...the gene features and annotation were first obtained from GENCODE, version 24." sources : "RNA-Seq analysis" chapter of the article |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | Usage of controlled vocabulary but not equivalent for each terms. We have no detail about the tissue in the data, just "muscle biopsy" and no difference develloped about "FSHD1" and "FSHD2" in the data. |
| R1 | A licence or usage terms are stated | 0 | No license found on the GEo series or in the article |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 2 | All the information are provided in the "RNA-Seq analysis" part of the article and the code is on a [GitHub repository](https://github.com/TapscottLab/FSHD-Biopsy-RNA-seq) |
| R3 | Raw counts are deposited, not only normalised values | 2 | The raw counts are deposited on [GEO](../data/raw/GSE115650_biopsy_genecounts.csv.gz)|
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1 | FSHD and Control groups can be rebuild but we have to search in the article on the Figure 1, manually, name by name, all the samples to reproduce the RNA group used |
| R5 | The deposited files and the paper agree on the number of samples | 1 | There is 43 samples on the GEO series and 43 on the article, BUT we have to dig into the article to know that it is 45-2 which represent the 36-2 FSHD person + 9 control (the number isn't explicite and the article cite "36 subjects" a lot). Plus, there is a missmatch on the 01-0022 file, it doens't change the samples but it complicate it's comprehension|
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | The miss match on the name of 01-0022 sample and the complexity to rebuild the group because they are not explicit make this criterion 1/2 |
| **Total** | | **22/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- Thresholds - RNA group missing (estimation with the Figure 1) - Grades are not specified for the T1 and STIR score, no % limits (we keep the STIR=0 and T1=0 vs >0 as it is in the [sample_table.csv](../results/step1_audit/sample_table.csv))
- Covariates - No individual GENDER and AGE for the 9 controls (We have to exclude it) - How did they handle the natch cofounding since controls are only in batch3 and batch4
- Versions - Difference inside the protocol, R version is 3.4 in the paper and 3.5 in the code 
- Sample Exclusions - No details about the 2 excluded ID's who failed the RNA extraction - Missmatch between the paper and the data for the 01-0022-1 subject (I choose to manually remove the ...-1 to keep 01-0022)
