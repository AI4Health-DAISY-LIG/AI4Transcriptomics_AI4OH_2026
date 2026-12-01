"""Settings for GSE115650 (bulk RNA-seq, FSHD muscle biopsies, Wang et al. 2019)."""

from pathlib import Path

ACC = "GSE115650"

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"

# Series-level supplementary files on GEO. Only the raw gene counts feed steps 2 and 3.
COUNTS_FILE = "GSE115650_biopsy_genecounts.csv.gz"  # raw counts, 1.6 MB
OPTIONAL_FILES = [
    "GSE115650_biopsy_FPKM.csv.gz",  # FPKM, 8.2 MB (not for DESeq2)
    "GSE115650_biosy_normalized_genecounts.csv.gz",  # DESeq2-normalised, 6.7 MB (the typo is GEO's)
    "GSE115650_biopsy.dds.rda.gz",  # R object (DESeqDataSet), 14.9 MB, needs R
]

# The counts use GENCODE v24 gene identifiers and no file on GEO gives the gene symbols.
# Step 1 downloads the annotation the authors name (38.7 MB, one request) and extracts
# one row per gene into data/processed/gene_names.csv.
ANNOTATION_FILE = "gencode.v24.annotation.gtf.gz"
ANNOTATION_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_24/"
    + ANNOTATION_FILE
)
GENE_NAMES = PROCESSED / "gene_names.csv"

# Column of the sample table that defines the condition, and short labels for it.
CONDITION_COL = "char:subject status"
CONDITION_LABELS = {
    "Control": "Control",
    "Facioscapulohumeral muscular dystrophy (FSHD)": "FSHD",
}
REFERENCE_LEVEL = "Control"

# Variables to cross-tabulate against the condition in step 1 and to colour the PCA in step 2.
# Decide in your report which ones are technical and which ones are biological.
TECHNICAL_VARS = ["char:batch", "instrument_model", "char:tissue"]
BIOLOGICAL_VARS = ["char:gender", "char:age"]
# Pathology, MRI and RNA-seq score variables deposited by the authors.
PATHOLOGY_VARS = [
    "char:stir",
    "char:active",
    "char:inflam",
    "char:path.score",
    "char:rnaseq.rank",
    "char:rnaseq.score",
    "char:fat.fraction",
    "char:t1",
]

# Add two infer variables from th meta data
INFER_VARS = ["char:infer_gender", "char:site"]

# The four DUX4 target genes the paper uses as biomarkers, by symbol as the paper names them.
BIOMARKERS = ["LEUTX", "KHDC1L", "PRAMEF2", "TRIM43"]
# The authors' group (1 to 4) and score for each FSHD biopsy, as deposited on GEO.
GROUP_COL = "char:rnaseq.rank"
SCORE_COL = "char:rnaseq.score"


# Outliers found by the PCA methods in step2 QC
OUTLIERS = ["01-0037", "32-0016"]

DUX4_TARGET_GENES = [
    "ENSG00000180532.10",
    "ENSG00000133101.9",
    "ENSG00000116721.9",
    "ENSG00000116726.4",
    "ENSG00000120952.4",
    "ENSG00000124900.12",
    "ENSG00000128253.13",
    "ENSG00000144010.8",
    "ENSG00000144015.4",
    "ENSG00000157765.11",
    "ENSG00000163286.7",
    "ENSG00000166013.11",
    "ENSG00000168930.13",
    "ENSG00000169548.3",
    "ENSG00000171872.4",
    "ENSG00000178928.8",
    "ENSG00000179172.8",
    "ENSG00000182053.12",
    "ENSG00000182315.8",
    "ENSG00000182330.10",
    "ENSG00000187545.5",
    "ENSG00000204449.3",
    "ENSG00000204455.7",
    "ENSG00000204479.4",
    "ENSG00000204480.7",
    "ENSG00000204481.7",
    "ENSG00000204501.6",
    "ENSG00000204505.4",
    "ENSG00000204510.5",
    "ENSG00000205718.8",
    "ENSG00000213921.6",
    "ENSG00000215372.6",
    "ENSG00000225581.3",
    "ENSG00000230522.4",
    "ENSG00000232423.5",
    "ENSG00000235268.2",
    "ENSG00000236217.4",
    "ENSG00000237247.5",
    "ENSG00000237706.4",
    "ENSG00000239810.3",
    "ENSG00000243073.3",
    "ENSG00000249156.1",
    "ENSG00000249910.3",
    "ENSG00000250386.1",
    "ENSG00000251258.1",
    "ENSG00000251360.2",
    "ENSG00000254764.1",
    "ENSG00000256980.4",
    "ENSG00000257951.1",
    "ENSG00000258873.2",
    "ENSG00000269466.2",
    "ENSG00000270601.4",
    "ENSG00000279169.1",
    "ENSG00000279804.1",
]
