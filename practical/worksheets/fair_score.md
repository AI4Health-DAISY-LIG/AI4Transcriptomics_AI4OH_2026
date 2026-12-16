# FAIR score of the GEO series

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Score each criterion 0 (absent), 1 (partly), 2 (fully met). Write one line of
evidence per criterion: the GEO field, the file name or the sentence of the
paper you relied on. The total is out of 30. The number matters less than the
evidence, so do not round up.

|Principle|Criterion|Score (0 to 2)|Evidence|
|-|-|-|-|
|F1|The dataset has a persistent identifier (GEO accession, DOI of the paper)|2|GEO accession GSE115650 and publication DOI 10.1093/hmg/ddy364.|
|F2|Sample metadata are rich: condition, donor, sex, age, tissue, batch are present for every sample|1|`sample\_table.csv` and `missing\_values.csv` show complete condition, tissue and batch information, but age and sex are missing for all 9 controls and familial links are unavailable.|
|F3|The metadata point to the data files and the paper, and the paper points back to the accession|1|The GEO series lists supplementary files and PMID 30312408. The reciprocal accession reference in the original paper has not yet been verified.|
|F4|The series is indexed and searchable (GEO search, PubMed link)|2|GSE115650 is indexed in GEO DataSets and linked to PubMed PMID 30312408.|
|A1|The files can be retrieved by a standard protocol (HTTPS or FTP) without a login|2|The Step 1 script successfully downloaded GEO metadata and gene counts over HTTPS without authentication.|
|A2|The metadata stay available even if the files were withdrawn (GEO keeps the record)|1|The GEO FAQ confirms that published accession records are retained after withdrawal, although record content may be modified or partially removed. |
|I1|The data use an open, documented format (CSV or TSV, not a binary from one tool)|2|Gene counts, FPKM and normalized gene counts are available as compressed CSV files.|
|I2|Gene identifiers follow a named reference (which genome build, which annotation release?)|2|The GEO sample Data processing field specifies hg38 and GENCODE release 24.|
|I3|The metadata use controlled vocabularies, or at least consistent spelling, for condition and tissue|2|`sample\_table.csv` and `crosstab\_tissue.csv` show consistent condition classification and muscle biopsy tissue labels.|
|R1|A licence or usage terms are stated|2|The NCBI GEO Disclaimer provides general data-use terms, stating that NCBI does not restrict use or distribution of GEO data.|
|R2|The processing provenance is stated: aligner, annotation, counting method, software versions|1|GEO Data processing specifies Trimmomatic 0.32, TopHat/Bowtie2, hg38, GENCODE v24 and summarizeOverlap with IntersectionStrict mode. The complete software environment has not been established. |
|R3|Raw counts are deposited, not only normalised values|2| `GSE115650\_biopsy\_genecounts.csv.gz` contains deposited gene-level counts.|
|R4|The sample table lets you rebuild the groups compared in the paper without guessing|1|FSHD and control groups can be reconstructed, but missing individual clinical and sampling metadata limit reconstruction of more detailed comparisons.|
|R5|The deposited files and the paper agree on the number of samples|2|`counts\_header\_check.txt` confirms 43 samples, consistent with the RNA-seq cohort of 34 FSHD and 9 controls.|
|R6|A reader can tell which deposited file feeds which figure of the paper|1|GEO describes the contents of the deposited files, but an explicit mapping between individual files and published figures has not been established. |
|**Total**||**24/30**||

## What blocks the reproduction

* \- Individual age and sex values are missing for all nine controls.
* \- No family identifiers are available to model potential dependence between related participants.
* \- Detailed anatomical biopsy locations and recruitment sites are not explicitly recorded as dedicated sample-level variables.
* \- Sequencing batch is unevenly distributed across conditions, requiring a justified choice of statistical design.
* \- The identifier discrepancy between `01-0022-1` and `01-0022` requires a documented sample-matching decision.
* \- The complete original computational environment and all software package versions have not been established.
* \- The exact correspondence between deposited data files and published figures requires further investigation.







* \## Sources
* 
* \- \[GEO series GSE115650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115650)
* \- \[GEO sample record and processing provenance](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3186684)
* \- \[PubMed record](https://pubmed.ncbi.nlm.nih.gov/30312408/)
* \- \[Wang et al. (2019)](https://doi.org/10.1093/hmg/ddy364)
* \- \[NCBI GEO Disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
* \- \[Sample table](../results/step1\_audit/sample\_table.csv)
* \- \[Missing values](../results/step1\_audit/missing\_values.csv)
* \- \[Batch cross-tabulation](../results/step1\_audit/crosstab\_batch.csv)
* \- \[Counts header check](../results/step1\_audit/counts\_header\_check.txt)
* \- \[NCBI GEO FAQ](https://www.ncbi.nlm.nih.gov/geo/info/faq.html)

