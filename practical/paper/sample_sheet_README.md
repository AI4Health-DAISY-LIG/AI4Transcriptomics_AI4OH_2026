# Sample sheet documentation

## File
metadata_no_outliers.csv

## Structure
Each row represents one muscle-biopsy RNA-seq sample.
The first column contains the sample identifier and has no column heading.

## Columns used in the analysis

| Column | Description |
|--------|-------------|
| First column | Sample identifier used to match the count-matrix columns |
| condition | FSHD or Control |
| char:age | Participant age in years |
| char:gender | Sex as recorded in the deposited metadata |
| char:batch | Deposited experimental batch label |
| char:path.score | Overall histopathological severity score; higher values indicate more severe muscle pathology |
| char:inflam | Deposited histological inflammation score; higher values indicate greater inflammatory involvement |
| char:active | Deposited score for active myopathic changes, reflecting muscle-fiber necrosis/regeneration and/or inflammation |
| char:stir | MRI STIR abnormality score; values above zero indicate STIR positivity |
| char:t1 | MRI T1 fatty-infiltration score; higher values indicate greater fatty replacement |
| char:fat.fraction | MRI-derived fat fraction, expressed as a proportion; multiply by 100 to obtain a percentage |
| char:rnaseq.score | Authors' deposited four-gene FSHD biomarker score |
| char:rnaseq.rank | Authors' expression group, numbered 1–4 |

## Source
Metadata originate from GEO accession GSE115650:
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115650

## Missing values
Empty cells indicate missing or unavailable information.
They must not be interpreted as zero.

## Sample exclusions
This file contains the samples retained after PCA check. 

| Excluded sample | Reason | Script |
|-----------------|--------|--------|
| 32-0016 | Comparison with G1 FSHD patients and paper claims | practical/scripts/step2_qc_exploration.py |

## Alignment
Sample identifiers must be unique.
The metadata rows are reordered to match the count-matrix columns
before analysis.

## Interpretation
char:rnaseq.rank represents gene-expression groups, not MRI categories.
char:rnaseq.score contains the authors' scores, not the VST-based scores
calculated in this reproduction.