# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | The series has accession `GSE115650`, and the paper has DOI `10.1093/hmg/ddy364`. |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | The metadata include sample IDs, condition, tissue and batch, but age and sex were missing for all nine controls. |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | GEO lists the supplementary files and links the paper. The RNA-seq Methods in the PDF show `GSExxxxx` instead of the full accession. |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | I could find the series by accession in GEO, and its citation links to PubMed. |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | The series is public, and I retrieved the count file and GEO metadata without a login. |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 1 | The GEO FAQ says that records with published accessions are retained after withdrawal, but their contents may be modified. |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | The counts are provided as a compressed CSV (`.csv.gz`) and the metadata are available as plain-text SOFT. |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | The RNA-seq Methods specify hg38 and GENCODE v24. The count rows use versioned Ensembl gene IDs. |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 2 | The condition labels distinguish FSHD and controls consistently, and the GEO tissue field uses `muscle biopsy`. |
| R1 | A licence or usage terms are stated | 0 | I did not find an explicit dataset-specific licence or reuse terms in the GEO record or the paper. |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 2 | The RNA-seq Methods describe Trimmomatic 0.32, TopHat/Bowtie2 alignment, GENCODE v24 and `summarizeOverlaps` counting. |
| R3 | Raw counts are deposited, not only normalised values | 2 | The supplementary file `GSE115650_biopsy_genecounts.csv.gz` contains raw gene counts. |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1 | Condition and `rnaseq.rank` let me rebuild Control and G1–G4. I could not verify the exact sample membership of the MRI-normal and STIR-positive groups in Figure 2. |
| R5 | The deposited files and the paper agree on the number of samples | 2 | GEO lists 43 sample records and the count file has 43 sample columns, matching the paper's 34 FSHD RNA-seq biopsies and 9 controls. |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | GEO provides raw counts, normalized counts and FPKM files, but the paper does not clearly map each figure to a deposited file and its analysis settings. |
| **Total** | | **23/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

The paper did not specify the minimum count filter or all the PCA settings. I kept genes with at least 10 raw counts in at least 9 samples and used the 2,000 most variable genes for my main PCA.

The Methods did not specify the exact differential expression formula, significance cutoff or DESeq2 version. I used PyDESeq2, included batch in my main model and used `padj < 0.05`. I also ran a model without batch to see how the results changed.

Age and sex were missing for all nine controls. The GEO tissue field did not identify which muscle was sampled. I could not adjust for these variables.

The count column `01-0022-1` did not match the GEO `sample_id` field. I used the GEO `title` field to match all 43 samples and kept every biopsy.

I used VST in place of `rlog` to calculate the DUX4 score from the four biomarkers. I could not verify which biopsies were included in each MRI group in Figure 2.
