# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) | 2 | GEO accession `GSE115650` (`series_record.txt`) and paper DOI `10.1093/hmg/ddy364` |
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample | 1 | `sample_table.csv` and `missing_values.csv`: `batch` and `tissue` are present for all 43 samples, but `age`, `gender`, and clinical or MRI fields are missing for all 9 Control samples |
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession | 2 | `GSE115650_all.soft.txt` links to supplementary files and PMID `30312408`, and Wang et al. (2019) Data Availability states `GSE115650` |
| F4 | The series is indexed and searchable (GEO search, PubMed link) | 2 | Indexed in NCBI GEO (`GSE115650`) and linked to PubMed (`PMID: 30312408`) and PMC (`PMC6337697`) |
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login | 2 | Downloaded directly via standard HTTPS URLs from NCBI GEO without authentication (`scripts/geo.py`) |
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) | 2 | NCBI GEO maintains persistent accession metadata records (`GSE115650` SOFT record) independently of supplementary data files |
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) | 1 | Main count matrix (`GSE115650_biopsy_genecounts.csv.gz`) is open CSV, though a binary R object (`GSE115650_biopsy.dds.rda.gz`) is also deposited |
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) | 1 | Count matrix uses versioned Ensembl IDs (`ENSG...`) without gene symbols, so genome release (GENCODE v24 / GRCh38) must be inferred from Methods and mapped via `gencode.v24.annotation.gtf.gz` |
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue | 1 | `char:subject status` (`FSHD` vs `Control`) and `char:tissue` (`muscle biopsy`) are spelled consistently, but `char:sample_id` (`01-0022`) mismatches the count matrix header (`01-0022-1`) and no ontology terms are used |
| R1 | A licence or usage terms are stated | 0 | No explicit data licence or reuse terms are stated in `GSE115650_all.soft.txt` |
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions | 1 | Paper Methods describe alignment, counting, and DESeq2 workflow, but exact software versions and parameters are not fully recorded in GEO |
| R3 | Raw counts are deposited, not only normalised values | 2 | Unnormalized raw integer gene counts are deposited in `GSE115650_biopsy_genecounts.csv.gz` alongside FPKM and normalized counts |
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing | 1 | `char:subject status` separates FSHD (34) from Control (9), and `char:rnaseq.score` and `char:rnaseq.rank` allow rebuilding Groups 1 to 4, but group assignment (`G1` to `G4`) is not stored as an explicit column in GEO |
| R5 | The deposited files and the paper agree on the number of samples | 2 | Both Wang et al. (2019) and `GSE115650` (`sample_table.csv` and `GSE115650_biopsy_genecounts.csv.gz`) contain 43 muscle biopsies (34 FSHD, 9 Control) |
| R6 | A reader can tell which deposited file feeds which figure of the paper | 0 | Neither the GEO record nor the paper maps each supplementary file (`genecounts`, `FPKM`, `normalized_genecounts`, `dds.rda`) to specific figures |
| **Total** | | **19/30** | |


## What blocks the reproduction

1. Sample ID mismatch in join: `char:sample_id` uses `01-0022` whereas the count matrix column and GEO `title` use `01-0022-1`, causing a naive join on `sample_id` to silently drop one FSHD sample.
2. Missing covariates for all 9 controls: Age, sex, and MRI or pathology variables are completely absent for the 9 Control samples in GEO (`missing_values.csv`), preventing adjustment for age or sex in differential expression models.
3. Unbalanced batch design (confounder): Batches I and II contain only FSHD biopsies and zero Controls (`crosstab_batch.csv`), requiring explicit batch adjustment (`~ batch + condition`) not detailed as a formula in the main text.
4. Missing gene symbols and unspecified parameters: The count matrix only provides versioned Ensembl IDs (requiring external GENCODE v24 mapping), low-count filtering thresholds are not explicitly stated, and `PyDESeq2` lacks R's `rlog` transformation used for the 4-gene biomarker score (requiring a `log2(CPM + 1)` substitute).

-
