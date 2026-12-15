# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GEO accession GSE115650; paper DOI 10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | condition, tissue, batch for all 43; sex and age missing for all 9 controls (missing_values.csv) |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | GEO record has pubmed_id 30312408 and links the 4 files; but the paper never gives the accession: it says the data were "deposited to GEO series GSExxxxx" (Materials and Methods) |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | found by GEO search; linked from PubMed 30312408 |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | step 1 downloaded all files over HTTPS/FTP from NCBI, no login |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | GEO series record GSE115650, public since Sep 2018, last updated Mar 2019 |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | counts, FPKM and normalised counts are CSV; only the extra DESeqDataSet is an R binary (.rda) |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | data_processing states hg38 and GENCODE v24 |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | controls labelled "Group1_Control" next to "Group1_FSHD"; file name "biosy_normalized" misspelt; title 01-0022-1 vs sample_id 01-0022 |
| R1 | A licence or usage terms are stated | 0 | no licence or terms of use in the GEO series record (series_record.txt) |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | data_processing names Trimmomatic 0.32, Bowtie2 2.2.6, GENCODE v24, summarizeOverlaps IntersectionStrict; TopHat version written "21.0" (likely 2.1.0); R and Bioconductor versions are not in GEO, only in the paper (R 3.4, Bioconductor 3.5) |
| R3 | Raw counts are deposited, not only normalised values | 2 | raw counts deposited: GSE115650_biopsy_genecounts.csv.gz |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 | source_name_ch1 encodes the groups (Group1_FSHD to Group4_FSHD, Group1_Control); no dedicated group column |
| R5 | The deposited files and the paper agree on the number of samples | 2 | paper: RNA-Seq on "34 of the 36 FSHD subjects and on nine control quadriceps muscle biopsies"; counts file has 43 columns (34 FSHD + 9 controls) |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 0 | GEO describes the content of each file but not which file feeds which figure |
| **Total** | | **22/30** | F 6/8, A 4/4, I 5/6, R 7/12 |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

1. **Sample matching ambiguity:** Sample 01-0022-1 has inconsistent identifiers between `title` and `sample_id` (same GEO record GSM3186680; 43/43 matches with title vs 42/43 with sample_id). The researcher must decide which identifier to trust. I chose to match samples using `title`.

2. **Software version uncertainty:** TopHat version given as "21.0" (likely 2.1.0); GEO gives no R or Bioconductor version (the paper states only R 3.4 and Bioconductor 3.5, without package versions), so the counts cannot be regenerated with certainty.

3. **Gene filtering and PCA settings:** the paper gives no gene filtering rule and does not say which values, transformation or genes its PCA (Figure 3) used. I kept >= 10 counts in >= 9 samples and log2 CPM of the 2000 most variable genes (see `step2_qc.md`).
