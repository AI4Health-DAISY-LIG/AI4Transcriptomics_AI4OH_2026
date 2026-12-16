# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | `series_record.txt` gives `geo_accession = GSE115650`, BioProject `PRJNA475678`, SRA `SRP150311`, `pubmed_id = 30312408`; paper has DOI `10.1093/hmg/ddy364` and `PMC6337697`. |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | `char:subject status`, `char:sample_id`, `char:batch`, and `char:tissue` exist for all 43 samples, but `char:age` and `char:gender` are absent for all 9/9 controls (`missing_values.csv`), specific muscle site is missing for all 43 samples, and `char:path.score`/`inflam`/`active` are missing for 2 FSHD samples (`32-0011`, `32-0016`). |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 1 | `series_record.txt` links to all 4 supplementary files (`supplementary_file`) and to `pubmed_id = 30312408`, but the published paper fails to point back to `GSE115650` (Materials and Methods prints the placeholder `"deposited to GEO series GSExxxxx"`). |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | Publicly indexed in NCBI GEO since Sep 04 2018 (`status = Public on Sep 04 2018`) and cross-linked to PubMed (`30312408`), BioProject (`PRJNA475678`), and SRA (`SRP150311`). |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | SOFT record and `GSE115650_biopsy_genecounts.csv.gz` (plus the other 3 supplementary files) download directly over anonymous HTTPS/FTP via `scripts/step1_fetch_and_audit.py`. |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | Series (`GSE115650`) and sample (`GSM3186670`–`GSM3186712`) SOFT records are archived persistently by NCBI GEO independently of supplementary files. |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 1 | Count, FPKM, and normalized tables are open `.csv.gz` files, but one supplementary file is an R binary (`GSE115650_biopsy.dds.rda.gz`), column schemas are undocumented, and `GSE115650_biosy_normalized_genecounts.csv.gz` contains filename typos (also `bopsy_normalized_genegoutns.csv` in `data_processing`). |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 2 | `sample_table.csv` (`data_processing`) names genome build `hg38` and `GENCODE, version 24`; raw count row IDs match the versioned Ensembl IDs in `gencode.v24.annotation.gtf.gz` (60,554 genes extracted into `gene_names.csv`). |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | Spelling is consistent (`Control` vs `Facioscapulohumeral muscular dystrophy (FSHD)` and `muscle biopsy`), but no standard ontology terms (e.g., MONDO/UBERON) are used, `char:tissue` collapses 4 distinct muscles into `"muscle biopsy"`, and `GSM3186680` has inconsistent IDs (`title = 01-0022-1` vs `char:sample_id = 01-0022`). |
| R1 | A licence or usage terms are stated | 0 | No data license or reuse terms appear anywhere in `series_record.txt` or the GSM SOFT records (and the paper states Oxford University Press `"All rights reserved"`). |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | Upstream steps list `Trimmomatic-0.32`, `Tophat-21.0` (typo for `2.1.0`)/`Bowtie2-2.2.6`, `hg38`, `GENCODE v24`, `GenomicAlignment::summarizeOverlap` (`IntersectionStrict`), and the paper notes `R/3.4` and `Bioconductor 3.5`; however, exact DESeq2/GOSeq versions, gene-filtering thresholds, DE design formula, and PCA settings are omitted. |
| R3 | Raw counts are deposited, not only normalised values | 2 | Unnormalized integer gene counts are deposited in `GSE115650_biopsy_genecounts.csv.gz` (27,506 genes × 43 samples, pre-filtered from 60,554 GENCODE v24 genes) alongside FPKM and DESeq2-normalized counts. |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1 | `char:rnaseq.rank` (groups 1–4 for FSHD) and `char:subject status` are deposited, but joining on `char:sample_id` drops `01-0022-1` (`counts_header_check.txt`), controls are labeled `Group1_Control` in `source_name_ch1` while `char:rnaseq.rank` is empty, and exact clustering cutoffs and muscle-type labels are absent. |
| R5 | The deposited files and the paper agree on the number of samples | 2 | Both the paper (Results: 34 of 36 FSHD subjects + 9 control quadriceps biopsies) and GEO (`counts_header_check.txt`: 43 GSM records and 43 columns in the counts CSV = 34 FSHD + 9 Control) agree on 43 RNA-seq samples (with 2 FSHD RNA-seq samples lacking histology scores, matching the paper's 8 group 1 samples with pathology). |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 1 | `data_processing` lists the 4 supplementary files, and the paper mentions DESeq2 `rlog` (Fig. 1) and `log10 RPKM` (Figs. 4–5), whereas GEO provides `FPKM` and `normalized_genecounts` (not RPKM or rlog) and never specifies which file generates which figure or supplementary table. |
| **Total** | | **21/30** | Findability 6/8, Accessibility 4/4, Interoperability 4/6, Reusability 7/12. |

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- **Missing GEO accession in the paper (`F3`):** The paper prints `"GEO series GSExxxxx"` instead of `GSE115650`, forcing readers to search GEO by title/PMID to locate the data.
- **Sample ID mismatch (`I3`, `R4`):** Count column `01-0022-1` matches `title` (`GSM3186680`) in GEO, not `char:sample_id` (`01-0022`); joining on `char:sample_id` silently drops this biopsy unless manually resolved.
- **Missing covariates for all controls (`F2`):** `char:age` and `char:gender` are missing for all 9/9 control biopsies in GEO, and the specific muscle sampled (quadriceps vs tibialis anterior vs gastrocnemius vs hamstring) is missing for all 43 samples, making it impossible to adjust for age, sex, or muscle type in differential expression from GEO alone.
- **Unbalanced sequencing batches (`char:batch`):** Batches I and II contain only FSHD samples (0 controls), while controls occur only in Batches III and IV; the paper does not state whether or how batch was accounted for in its DE design.
- **Undocumented downstream analysis details (`R2`, `R6`):** Exact DESeq2/GOSeq versions, low-count gene-filtering thresholds, PCA gene-selection count (`n_top`) and scaling, exact DE design formula, and exact cutoffs separating groups 1–4 are not stated in GEO or the paper's Methods section.
- **No explicit data license (`R1`):** No reuse license is attached to the GEO series, creating legal ambiguity for automated or secondary reuse.
