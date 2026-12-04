# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GEO accession GSE115650 (`geo_accession` in `series_record.txt`) and paper DOI 10.1093/hmg/ddy364 |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | All 43 samples have a condition, a batch and a `sample_id`, but none of the 9 controls has a sex or age (`missing_values.csv`). `tissue` only says "muscle biopsy", not which muscle. No field shows which donors are related |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | GEO links to the paper (`pubmed_id = 30312408`) and to four data files (`supplementary_file`). The paper doesn't give the real accession: "deposited to GEO series GSExxxxx" |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | The GEO record is public and links to PubMed (`pubmed_id`), BioProject PRJNA475678 and SRA SRP150311 (`series_record.txt`) |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | `step1_fetch_and_audit.py` downloaded the record and the counts over HTTPS, without a login |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 1 | The GEO record is separate from the data files, but the series record doesn't say it would stay online without them. I didn't check GEO's policy |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | The counts, FPKM and normalised counts are `.csv.gz` files, described in `data_processing`. The `.rda` file needs R, but I can get the raw counts without it |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | `data_processing` gives hg38 and GENCODE version 24. All 27,506 identifiers in the counts are in GENCODE v24 |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | The spelling is consistent (2 values for `subject status`, 1 for `tissue`), but these are free text with no ontology terms. Also, `source_name_ch1` calls the controls "Group1_Control", but group 1 is also an FSHD group |
| R1 | A licence or usage terms are stated | 0 | `series_record.txt` has no licence or usage terms. The article says "All rights reserved" but gives no terms for the data. I didn't check GEO's general policy |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | `data_processing` gives Trimmomatic 0.32, Bowtie2 2.2.6, GENCODE v24 and summarizeOverlaps (IntersectionStrict). But "Tophat-21.0" is unclear, and it doesn't say how reads were filtered. The paper gives R 3.4 and Bioconductor 3.5, but no DESeq2 version |
| R3 | Raw counts are deposited, not only normalised values | 2 | `GSE115650_biopsy_genecounts.csv.gz` has 27,506 genes x 43 samples, and all values are integers |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1 | `subject status` gives the controls and `rnaseq.rank` gives the four FSHD groups (10, 5, 13, 6). But "Group1_Control" is confusing, and nothing explains why one analysis uses 8 group 1 biopsies instead of 10 |
| R5 | The deposited files and the paper agree on the number of samples | 2 | The paper has RNA-seq for 34 FSHD subjects and 9 controls. This matches the 43 GEO records (34 + 9) and the 43 count columns (`counts_header_check.txt`) |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 0 | `data_processing` describes the files but doesn't mention any figure. The main text doesn't link the deposited files to the figures either. I didn't check the authors' R code |
| **Total** | | **20/30** | F 6/8, A 3/4, I 5/6, R 6/12 |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

This list is based on the GEO record and the main text. I haven't checked the
supplementary archive or the authors' R code yet
([link in the Methods](https://github.com/TapscottLab/FSHD-Biopsy-RNA-seq)). They
may fill some of these gaps.

Already decided in step 1:

- **Sample name:** one biopsy is called `01-0022-1` in the counts but `01-0022` in
  `sample_id`, and GEO doesn't say why. I keep it and join on `title`.

To decide in the next steps:

- **Gene filter (step 2):** there is no rule for removing low-count genes.
- **Outliers (step 2):** the paper calls 01-0037 and 32-0016 outliers, but it
  doesn't say they were removed from the main analysis.
- **Design (step 3):** there is no design formula or list of covariates. GEO has a
  batch field, but the main text doesn't mention batch.
- **Significance (step 3):** there is no threshold for the differential
  expression. The paper only says that genes met "the criteria to be called
  elevated".
- **Software (step 3):** there is no DESeq2 version. I also use PyDESeq2 instead
  of the R package.
- **Score (step 4):** the Results mention "normalized read counts", but the Methods
  mention DESeq2's regularized log2. PyDESeq2 doesn't have this transformation, so
  I need to choose a substitute.
- **Groups (step 4):** there is no distance or linkage method for the hierarchical
  clustering. I use the groups from GEO.

Cannot be fixed with the GEO fields:

- **Sex and age:** they are missing for all 9 controls, so I can't adjust for them.
- **Muscle:** GEO doesn't give it for each FSHD biopsy. The controls are
  quadriceps, but most of the FSHD biopsies in the paper come from other leg
  muscles.
- **Site and family links:** GEO has no field for either. The `sample_id` prefix
  could be the site, but I couldn't confirm it.
- **Accession:** the main text only says "GSExxxxx". I can link the paper to
  GSE115650 because GEO gives its `pubmed_id`.
