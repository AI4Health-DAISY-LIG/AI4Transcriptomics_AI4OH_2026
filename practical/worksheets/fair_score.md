# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) |2|geo_accession = GSE115650 and DOI = https://doi.org/10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample |0|sex and age are missing for the 9 controls 'missing_values.csv', no information on donor and which muscle tissue sample come from.|
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession |1|On GEO, 'series_record.txt' : "pubmed_id = 30312408". In the article, in Materials and Methods, it's written : "The RNA-seq data and gene counts have been deposited to GEO series GSExxxxx." They forgot to remplace.|
| F4 | The series is indexed and searchable (GEO search, PubMed link) |2|'GEO data sets' in related informations on pubmed and I could find the GEO data sets when searching the article name on GEO.|
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login |2|In 'geo.py', the series record in SOFT text format and the supplementary files on the GEO FTP server, served over HTTPS.|
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) |2|It is stated clearly on GEO FAQ that GEO cannot delete records that have been cited in a published manuscript or preprint.|
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) |2|Yes, they are .csv or .txt format|
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) |2|In 'sample_table.csv" you can read that "the preprocessed reads were aligned to genome build hg38" and "To profile the gene expression, the gene features and annotation were first obtained from GENCODE, version 24."|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue |1|In 'sample_table', for "subject_status" there is "FSHD" or "control". For "tissue", there is only one value. For "source_name", there are 5 groups and "Group1_control" and "Group1" is too ambiguous.|
| R1 | A licence or usage terms are stated |0|I've searched for "licence" in 'series_record.txt' and couldn't find anything. |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions |2|In the 'sample_table',aligner = Tophat-21.0/Bowtie2-2.2.6 , annotation = GENCODE version 24, counting method = "Bioconductor function GenomicAlignment::summarizeOverlap() with IntersectionStrict mode"|
| R3 | Raw counts are deposited, not only normalised values |2|raw counts are in 'GSE115650_biopsy_genecounts.csv.gz'|
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing |1|yes thanks to the variables "source_name" and "rna.rank", but you don't know how they made the groups.|
| R5 | The deposited files and the paper agree on the number of samples |1|Yes except that you don't have any information on GEO of the two samples whitout RNA sequençing, even if they weren't used for analysis.|
| R6 | A reader can tell which deposited file feeds which figure of the paper |0|Nothing mentioned in GEO files about figures and in the article there's no link with the GEO files.|
| **Total** | | **20/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

-No information about why there's a sample for which title and sample_ID don't match (01-0022-1 and 01-0022). Consequence : They are most likely the same so I decided to join on "title" and keep the sample.
-No information about the controls age, sex. Consequence : they cannot be used as covariates in any design that includes controls and I cannot check if the groups are balanced for these variables.
-GEO accession code is not explicitly mentioned in the article,"The RNA-seq data and gene counts have been deposited to GEO series GSExxxxx." They forgot to replace. No consequence for me but that could prevent the reader from finding the files. 
-No information about the two sites where the study was conducted. The sample IDs start with either -01 or -32. Consequence : if this is the site, I cannot separate a site effect from a batch effect or from the condition and the site cannot be put in the design.
-No information about which muscles the samples come from. Consequence : I know from the article that every control comes from a quadriceps but FSHD come from several muscles, the muscle is linked to the condition and the variance could be explained by the muscle source rather than the condition --> confounder
-No information about which donor the samples come from. Consequence : I coudn't decide if 01-0022 and 01-0022-1 are the same sample, I had to guess based on clues. 
-No information about which samples are FSHD1 or FSHD2. Consequence : I know from the article that only two samples are FSHD2, but I can't know which ones. 

-No information about the tresholds for gene filtering in the article. Consequence : I had to choose my own rule (>= 10 counts in >= 5 samples) based on DESeq2 rule.
-No information about the number of most variable genes used for the PCA analysis in the article. Consequence : I had to choose the threshold myself, I did the test for 500, 1000 and 2000 genes and it didn't change much so I kept 2000 most variable genes for the analysis.
-No information about how the groups were made : we know from the article (results : DUX4 candidate biomarkers elevated in FSHD samples) that the groups were made by hierarchical clustering based on the expression levels of the subset of 4 candidate biomarkers, but we don't have the details. Consequence : I have to rely on the groups deposited on GEO as they are. 

