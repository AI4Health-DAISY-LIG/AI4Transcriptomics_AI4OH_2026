# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | Persistent GEO accession `GSE115650` (`results/step1_audit/series_record.txt`, line 2), DOI `10.1093/hmg/ddy364`, PMID `30312408`, PMCID `PMC6337697`. |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | Condition, batch, and generic `char:tissue = muscle biopsy` exist for all 43 GSMs, but `char:age` and `char:gender` are absent for all 9 controls (`results/step1_audit/missing_values.csv`), exact biopsied muscle is omitted from GEO, and donor relatedness (spouse/parent/sibling) is missing. |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | `series_record.txt` lists `pubmed_id = 30312408` and all 4 supplementary files, but Wang et al. (2019) Methods (*RNA-Seq analysis*) literally prints placeholder `GSExxxxx` instead of `GSE115650`. |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | Publicly indexed on NCBI GEO (`GSE115650`) and cross-linked to BioProject `PRJNA475678`, SRA `SRP150311`, and PubMed `30312408` (`series_record.txt`, lines 6, 83–84). |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | SOFT record and supplementary files download directly over HTTPS without authentication (`scripts/geo.py`, `results/step1_audit/series_record.txt`). |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | Deposited in NCBI GEO, which retains persistent series and sample SOFT metadata independently of supplementary downloads. |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 2 | Raw counts (`GSE115650_biopsy_genecounts.csv.gz`), FPKM, and normalized counts are open gzipped CSVs (alongside an optional R binary `GSE115650_biopsy.dds.rda.gz`). |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | Versioned Ensembl/GENCODE gene IDs (`ENSG...`) matching `hg38` and `GENCODE, version 24` stated in GSM `data_processing` (`sample_table.csv`), though symbols are not supplied in GEO and require fetching `gencode.v24.annotation.gtf.gz`. |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | Free-text strings for condition and `muscle biopsy` are spelled consistently across GSMs, but no ontology CURIEs (e.g., MONDO, UBERON) are used; `char:sample_id` (`01-0022`) mismatches the counts header (`01-0022-1`), and filenames/text contain typos (`biosy_normalized_genecounts.csv.gz`, `Tophat-21.0`). |
| R1 | A licence or usage terms are stated | 0 | No data licence (e.g., CC0 or CC BY) is stated in `series_record.txt` or any GSM record; the published paper states Oxford University Press "All rights reserved". |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | `Trimmomatic-0.32`, `Tophat-21.0` [sic]/`Bowtie2-2.2.6`, `hg38`, `GENCODE v24`, `summarizeOverlaps(IntersectionStrict)`, `R/3.4`, and `Bioconductor 3.5` are named, but exact DESeq2/GOSeq versions, count pre-filtering rules (60,554 → 27,506 genes), DE design formulas, covariates, and significance cutoffs are omitted from both GEO and Methods. |
| R3 | Raw counts are deposited, not only normalised values | 2 | Raw integer counts are deposited in `GSE115650_biopsy_genecounts.csv.gz` (27,506 genes × 43 samples, `int64`), separate from FPKM and DESeq2-normalized matrices. |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 2 | `char:subject status` and `char:rnaseq.rank` (1–4) exactly reproduce Control (n=9) and FSHD Groups 1–4 (n=10, 5, 13, 6) reported in Results and Fig. 1 (`results/step1_audit/sample_table.csv`). |
| R5 | The deposited files and the paper agree on the number of samples | 1 | Both report 43 RNA-seq biopsies (34 FSHD, 9 Control), but joining on `char:sample_id` matches only 42/43 because of the `01-0022` vs `01-0022-1` discrepancy (`results/step1_audit/counts_header_check.txt`); in addition, 36 FSHD subjects were recruited (33 with pathology, 34 with RNA-seq, 32 with both). |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | GSM `data_processing` briefly describes the four files and figure captions mention `rlog` (Fig. 1) and `log10(RPKM)` (Figs. 4–5), but neither GEO nor Methods explicitly maps each deposited file and gene filter to each figure/table. |
| **Total** | | **22/30** | |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- **Missing data licence (R1 = 0/2):** No reuse licence is declared on GEO.
- **Broken paper-to-GEO link (F3 = 1/2):** Published Methods literally state `GSExxxxx` instead of `GSE115650`.
- **Sample ID mismatch (`01-0022` vs `01-0022-1`):** Joining on `char:sample_id` silently drops GSM3186680 (Group 3 FSHD); must join on GEO `title`.
- **Missing covariates for all 9 controls (F2 = 1/2):** Control sex, age, exact muscle sampled, and familial relationship to FSHD cases (spouse/parent/sibling) are absent from GEO, preventing adjustment for age, sex, muscle type, or family dependence.
- **Undocumented gene pre-filtering and DE specification (R2 = 1/2):** The deposited count matrix already contains 27,506 genes (down from 60,554 in GENCODE v24) with no stated filter; Methods do not specify the DESeq2 design formula (whether `batch` was included), filtering rule, fold-change/padj thresholds, or exact DESeq2 version.
- **Software/method incompatibility (`rlog`):** Wang et al. compute the four-gene biomarker score on DESeq2 `rlog`-transformed counts, which PyDESeq2 does not implement, requiring a documented substitute (`log2(size-factor-normalized counts + 1)` or `vst`).
- **Missing gene symbols on GEO:** Count rows use versioned GENCODE v24 Ensembl IDs (`ENSG...`) with no gene symbol table deposited on GEO, requiring external download of `gencode.v24.annotation.gtf.gz`.
