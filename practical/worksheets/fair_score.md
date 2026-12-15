# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

| Principle | Criterion | Score (0 to 2) | Evidence |
|-----------|-----------|----------------|----------|
| F1 | The dataset has a persistent identifier (GEO accession, DOI of the paper) |2| The series has GEO accession GSE115650, and the paper has DOI 10.1093/hmg/ddy364.|
| F2 | Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample |1| In missing_values.csv, age and sex are recorded for 34/34 FSHD samples and 0/9 controls. The tissue field only says muscle biopsy.|
| F3 | The metadata point to the data files and the paper, and the paper points back to the accession |1| GEO lists the supplementary files and links to PMID 30312408. The paper's RNA-Seq Methods print GSExxxxx in place of the actual accession.|
| F4 | The series is indexed and searchable (GEO search, PubMed link) |2| The series can be found through GEO DataSets by accession, and its record links to the paper in PubMed.|
| A1 | The files can be retrieved by a standard protocol (HTTPS or FTP) without a login |2| In Step 1, I downloaded the GEO SOFT record and the raw counts CSV over HTTPS without signing in.|
| A2 | The metadata stay available even if the files were withdrawn (GEO keeps the record) |2| The GEO FAQ says records cited in a publication are retained with a withdrawal notice, although some record content may be removed.
| I1 | The data use an open, documented format (CSV or TSV, not a binary from one tool) |2| The raw, normalized and FPKM count tables are available as compressed CSV files. An R object is also provided|
| I2 | Gene identifiers follow a named reference (which genome build, which annotation release?) |2| The paper specifies the hg38 reference genome and GENCODE release 24. gene_names.csv links Ensembl gene IDs to gene symbols.|
| I3 | The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue |2| My sample table has two consistent condition labels, FSHD and Control. All 43 records use muscle biopsy as the tissue label.|
| R1 | A licence or usage terms are stated |1| NCBI states that it places no restrictions on GEO data use or distribution and notes that submitters may assert rights. I did not find a dataset-specific licence on the series record.|
| R2 | The processing provenance is stated: aligner, annotation, counting method, software versions |2|	The RNA-Seq Methods identify Trimmomatic 0.32, TopHat/Bowtie2, GENCODE v24 and summarizeOverlaps in IntersectionStrict mode.|
| R3 | Raw counts are deposited, not only normalised values |2| GEO provides GSE115650_biopsy_genecounts.csv.gz alongside the normalized and FPKM tables. ncbi.nlm.nih.gov|
| R4 | The sample table lets you rebuild the groups compared in the paper without guessing |1| I could recover the 34 FSHD samples and 9 controls. char:rnaseq.rank is available for all 34 FSHD samples, but I have not verified the assignments against the paper sample by sample.|
| R5 | The deposited files and the paper agree on the number of samples |2| My audit found 43 count columns and 43 GEO records. The paper reports RNA-seq for 34 FSHD biopsies and 9 controls.|
| R6 | A reader can tell which deposited file feeds which figure of the paper |0| GEO lists multiple expression files. I could not identify from the paper or GEO which deposited file and transformation were used to generate Figure 3.|
| **Total** | | **24/30** | | 	**F 6/8 · A 4/4 · I 6/6 · R 8/12**

## What blocks the reproduction

List here what you could not find in GEO or in the paper and needed to decide
for yourself (thresholds, covariates, versions, sample exclusions). This list
feeds Part 2 of your report.

- Figure 3 inputs. I could not identify the exact deposited expression matrix, the low-count filter or the number of genes used for the published PCA. I used log2(CPM + 1), retained genes with at least 10 raw counts in at least 9 samples, and selected the 2,000 most variable genes for my main PCA. I tested count thresholds of 5 and 20 and gene sets of 1,000 and 5,000.
- Sample matching. The count column 01-0022-1 matched the GEO title but differed from char:sample_id (01-0022). I joined the tables by title and retained all 43 samples.
- Covariates. Control age and sex are missing from the audited GEO metadata. The tissue field does not identify the specific muscle sampled. These gaps limit which differences between FSHD and controls I can assess.
- Batch. All controls are in batches III and IV. I flagged batch as a potential confounder for the Step 3 comparison
