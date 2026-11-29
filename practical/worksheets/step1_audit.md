# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `data/raw/GSE115650_all.soft.txt` | 13.5 MB | GEO series (`GSE115650`) and all 43 sample (`GSM3186670`–`GSM3186712`) metadata records in SOFT format | Needed to build `sample_table.csv`, audit covariates/confounders, and verify provenance |
| `data/raw/GSE115650_biopsy_genecounts.csv.gz` | 1.7 MB | Raw unnormalized integer gene-level counts (27,506 GENCODE v24 gene IDs × 43 samples; already pre-filtered from the 60,554 genes in GENCODE v24) | Required primary input for Step 2 (QC/PCA), Step 3 (PyDESeq2), and Step 4 (biomarker score) |
| `data/raw/gencode.v24.annotation.gtf.gz` | 38.7 MB | GENCODE Release 24 (hg38) human gene annotation GTF | Needed to map versioned Ensembl gene IDs in the count matrix to gene symbols (`data/processed/gene_names.csv`, 3.4 MB, 60,554 genes), because no GEO file contains gene symbols |
| Optional GEO files (`GSE115650_biopsy_FPKM.csv.gz`, `GSE115650_biosy_normalized_genecounts.csv.gz`, `GSE115650_biopsy.dds.rda.gz`) | Not downloaded in Step 1 | Authors' FPKM table, DESeq2-normalized counts (typo in GEO filename), and R `DESeqDataSet` binary | Not needed for Steps 2–3 (PyDESeq2 requires raw counts); could be fetched later with `--optional` only to cross-check normalization |

## Sample table

- **Number of samples:** 43 (43 GSM records in `results/step1_audit/sample_table.csv`).
- **Condition groups and counts:** `FSHD`: 34 (`Facioscapulohumeral muscular dystrophy (FSHD)`), `Control`: 9 (`Control`). Within the 34 FSHD samples, the authors' deposited `char:rnaseq.rank` divides them into Group 1 = 10, Group 2 = 5, Group 3 = 13, Group 4 = 6 (9 controls have `NaN`).
- **Variables available per sample (49 columns of `sample_table.csv`):**
  - Identifiers & record fields: `gsm`, `title`, `geo_accession`, `status`, `submission_date`, `last_update_date`, `type`, `channel_count`, `source_name_ch1`, `organism_ch1`, `taxid_ch1`, `platform_id`, `series_id`, `relation`, `supplementary_file_1`, `data_row_count`.
  - Sample characteristics (`char:*`, 14 columns): `char:subject status`, `char:age`, `char:gender`, `char:path.score`, `char:inflam`, `char:active`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:tissue`, `char:rnaseq.score`, `char:rnaseq.rank`, `char:sample_id`, `char:batch`.
  - Protocol, platform & contact fields: `growth_protocol_ch1`, `molecule_ch1`, `extract_protocol_ch1`, `data_processing`, `instrument_model`, `library_selection`, `library_source`, `library_strategy`, `contact_name`, `contact_email`, `contact_laboratory`, `contact_department`, `contact_institute`, `contact_address`, `contact_city`, `contact_state`, `contact_zip/postal_code`, `contact_country`.
  - Derived by Step 1: `condition`.
- **Variables that have a value for one condition only (see `results/step1_audit/missing_values.csv`):** All 10 clinical/biological/MRI/pathology/RNA-seq variables below are present **only for FSHD** and **0/9 for Control**:
  - Present in 34/34 FSHD, 0/9 Control: `char:age`, `char:gender`, `char:stir`, `char:t1`, `char:fat.fraction`, `char:rnaseq.score`, `char:rnaseq.rank`.
  - Present in 32/34 FSHD, 0/9 Control: `char:path.score`, `char:inflam`, `char:active` (missing in 2 FSHD group 1 biopsies: `GSM3186698` / `32-0011` and `GSM3186709` / `32-0016`).

## Do the counts match the sample table?

`results/step1_audit/counts_header_check.txt` shows 43 columns in `GSE115650_biopsy_genecounts.csv.gz` and 43 GSM records in GEO:
- Matching on **`title`**: **43/43** matched (0 unmatched).
- Matching on **`char:sample_id`**: **42/43** matched — count column `01-0022-1` has no matching `char:sample_id`, while GEO record `GSM3186680` has `char:sample_id = 01-0022` and `title = 01-0022-1`.

**Decision:** `01-0022-1` in the counts matrix is unequivocally `GSM3186680` (a Group 3 FSHD male biopsy in Batch III). In Step 2 (`scripts/step2_qc_exploration.py`), I will join on `title` (instead of the default `char:sample_id`) so all 43 biopsies are retained rather than silently dropping `01-0022-1`.

## Cross-tabulations: condition against the other variables

From `results/step1_audit/crosstabs.md` (`crosstab_*.csv`):

### `char:batch`
| condition | I | II | III | IV | All |
|:---|---:|---:|---:|---:|---:|
| Control | 0 | 0 | 6 | 3 | 9 |
| FSHD | 5 | 5 | 16 | 8 | 34 |
| All | 5 | 5 | 22 | 11 | 43 |

- **Technical variable — unbalanced across conditions (confounder):** Batches I and II contain exclusively FSHD biopsies (0 controls), whereas controls appear only in Batches III and IV; therefore `char:batch` is a technical confounder that must be evaluated in PCA (Step 2) and modeled in differential expression (Step 3).

### `instrument_model`
| condition | Illumina HiSeq 2500 | All |
|:---|---:|---:|
| Control | 9 | 9 |
| FSHD | 34 | 34 |
| All | 43 | 43 |

- **Technical variable — balanced (constant):** All 43 samples were sequenced on an `Illumina HiSeq 2500`, so instrument model cannot confound condition comparisons.

### `char:tissue`
| condition | muscle biopsy | All |
|:---|---:|---:|
| Control | 9 | 9 |
| FSHD | 34 | 34 |
| All | 43 | 43 |

- **Technical/sampling variable — appears balanced in GEO, but is actually a confounder according to the paper:** GEO records every sample generically as `muscle biopsy`, concealing that all 9 controls come from the quadriceps whereas the 34 FSHD biopsies come from four different muscles (6 quadriceps, 14 gastrocnemius, 13 tibialis anterior, 1 hamstring).

### `char:gender`
| condition | female | male | missing | All |
|:---|---:|---:|---:|---:|
| Control | 0 | 0 | 9 | 9 |
| FSHD | 12 | 22 | 0 | 34 |
| All | 12 | 22 | 9 | 43 |

- **Biological variable — unbalanced and unadjustable from GEO:** Sex is completely missing for all 9/9 controls in GEO (and the paper reports controls were 6 females / 3 males = 67% female vs 35% female in FSHD RNA-seq), creating a biological imbalance that cannot be adjusted for using GEO metadata.

### `char:age`
| condition | [0, 30) | [30, 45) | [45, 60) | [60, 120) | missing | All |
|:---|---:|---:|---:|---:|---:|---:|
| Control | 0 | 0 | 0 | 0 | 9 | 9 |
| FSHD | 2 | 5 | 14 | 13 | 0 | 34 |
| All | 2 | 5 | 14 | 13 | 9 | 43 |

- **Biological variable — unbalanced and unadjustable from GEO:** Age is completely missing for all 9/9 controls in GEO (and the paper reports a control mean age of 35 years, range 19–56, vs FSHD mean age 54 years, range 20–75), creating a large biological imbalance (~19 years younger controls) that cannot be controlled in DE using GEO metadata.

## What the paper says about the samples and GEO does not

From Wang et al. (2019), *Hum Mol Genet* 28(3):476–486 ([PMC6337697](https://pmc.ncbi.nlm.nih.gov/articles/PMC6337697/)):

- **Specific muscle biopsied per sample:** The paper reports that all 9 control biopsies were taken from the **quadriceps**, whereas the 34 FSHD RNA-seq biopsies came from **quadriceps (6), gastrocnemius (14), tibialis anterior (13), and hamstring/biceps femoris (1)**. GEO omits the specific muscle for every sample (`char:tissue = muscle biopsy`).
- **Control subject demographics and kinship:** Controls were **6 females and 3 males**, mean age **35 years (range 19–56)**, recruited from **unaffected spouses, parents, or siblings** of FSHD individuals banked at the **University of Rochester** (genetically confirmed unaffected). GEO omits control age, sex, and relatedness entirely.
- **Recruiting site and needle type:** The 36 FSHD subjects were recruited equally at **two sites** (18 University of Washington, Seattle, using regular Bergstrom needles; 18 University of Rochester, using UCH-modified Bergstrom needles), whereas all 9 controls were banked at Rochester. Study site is not recorded as a column in GEO (though sample ID prefixes `01-` vs `32-` likely reflect site, this is undocumented in GEO).
- **Genetic subtype and D4Z4 repeat length:** The 36 FSHD subjects comprised **34 FSHD1 and 2 FSHD2** (confirmed by van der Maarel's lab; D4Z4 repeat length/genotype in Supplementary Table S1). GEO does not separate FSHD1 from FSHD2 per sample.
- **Clinical severity and strength:** Clinical Severity Score (CSS; mean 5, range 0–9) and hand-held dynamometer strength of the biopsied muscle are reported in the paper (and Table S1) but absent from GEO.
- **Individual histology sub-scores:** The 12-point `path.score` sums four 0–3 sub-scores (fiber size variability, central nucleation, interstitial fibrosis, necrosis/regeneration/inflammation); GEO only deposits `path.score`, `inflam`, and `active` (and omits them for `32-0011` and `32-0016`, matching the 33 total histology biopsies out of 36 recruited subjects).
- **Published accession placeholder:** The paper prints `"GEO series GSExxxxx"` in Materials and Methods instead of `GSE115650`.

## FAIR score

Total: **21/30** (see `worksheets/fair_score.md`). The two weakest criteria are:
1. **R1 (0/2 — No license or usage terms):** Neither the GEO series record nor the GSM records state any license for data reuse (and the paper states Oxford University Press *"All rights reserved"*).
2. **F2 (1/2 — Incomplete sample metadata)** alongside **F3 (1/2 — Broken paper→GEO link):** Control age and sex are 100% missing in GEO, specific muscle type is absent for all 43 samples, 2 FSHD samples lack pathology scores, and the paper prints `GSExxxxx` instead of `GSE115650`.

## Decisions I made

- **Primary inputs:** Use the raw gene counts (`GSE115650_biopsy_genecounts.csv.gz`) and GENCODE v24 annotation (`gencode.v24.annotation.gtf.gz`) as the sole inputs to Steps 2–3; defer optional GEO files (`FPKM`, `normalized_genecounts`, `biopsy.dds.rda.gz`) unless needed later for normalization checks.
- **Fix sample join in Step 2:** Join the counts matrix to `sample_table.csv` using `title` (43/43 match) rather than `char:sample_id` (42/43 match) so that biopsy `01-0022-1` (`GSM3186680`) is retained instead of silently dropped.
- **Confounder strategy for Steps 2–3:** Inspect `char:batch` in PCA (Step 2) and run PyDESeq2 both without (`~ condition` / `~ group`) and with (`~ batch + condition` / `~ batch + group`) batch adjustment in Step 3. Explicitly document in the report that **muscle type**, **age**, and **sex** are confounded with disease status but cannot be included in the DE design from GEO metadata alone.
