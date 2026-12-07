# Step 1: fetch and audit

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

Keep it short and factual. Take each number from `results/step1_audit/`.

## What I downloaded

| File | Size | What it holds | Why I need it (or not) |
|------|------|---------------|------------------------|
| `GSE115650_all.soft.txt` | 13.5 MB | GEO series record and one record per sample | Source of `series_record.txt` and `sample_table.csv` |
| `GSE115650_biopsy_genecounts.csv.gz` | 1.7 MB | Raw counts: 27,506 genes x 43 samples | Input of steps 2 and 3 and of the score in step 4 |
| `gencode.v24.annotation.gtf.gz` (GENCODE, not GEO) | 38.7 MB | GENCODE v24 annotation | Links the gene identifiers of the counts to the symbols the paper uses |

Not downloaded (optional): the FPKM file, the normalised counts and the
DESeqDataSet (`.rda`). I don't need them for the differential expression. I can
still use the first two later to check my normalisation.

## Sample table

Number of samples: 43

Condition groups and counts: 34 FSHD and 9 Control. GEO also puts the FSHD
biopsies into four groups (`rnaseq.rank`): 10 in group 1, 5 in group 2, 13 in
group 3 and 6 in group 4.

Variables available per sample (list the columns of `sample_table.csv`):

- Sample characteristics (`char:`): `subject status`, `age`, `gender`,
  `path.score`, `inflam`, `active`, `stir`, `t1`, `fat.fraction`, `tissue`,
  `rnaseq.score`, `rnaseq.rank`, `sample_id`, `batch`
- Identifiers and record: `gsm`, `title`, `geo_accession`, `status`,
  `submission_date`, `last_update_date`, `type`, `channel_count`,
  `source_name_ch1`, `organism_ch1`, `taxid_ch1`, `series_id`, `relation`,
  `supplementary_file_1`, `data_row_count`
- Protocol and sequencing: `growth_protocol_ch1`, `molecule_ch1`,
  `extract_protocol_ch1`, `data_processing`, `platform_id`, `instrument_model`,
  `library_selection`, `library_source`, `library_strategy`
- Contact: `contact_name`, `contact_email`, `contact_laboratory`,
  `contact_department`, `contact_institute`, `contact_address`, `contact_city`,
  `contact_state`, `contact_zip/postal_code`, `contact_country`
- Added by the script: `condition`

Variables that have a value for one condition only (see `missing_values.csv`):
ten variables have values for FSHD but for none of the 9 controls.

- `age`, `gender`, `stir`, `t1`, `fat.fraction`, `rnaseq.score` and `rnaseq.rank`
  are there for all 34 FSHD biopsies.
- `path.score`, `inflam` and `active` are there for 32 of them. The two without
  pathology values are 32-0011 and 32-0016, both in group 1.

## Do the counts match the sample table?

What `counts_header_check.txt` shows, and what you decided: there are 43 columns
in the counts and 43 records in GEO. All 43 column names match `title`, but only
42 match `sample_id`. The odd one out is GSM3186680: its title is `01-0022-1`,
as in the counts, but its sample_id is `01-0022`. GEO doesn't say what the `-1`
means.

Joining on `sample_id`, as the script did by default, would drop this biopsy
(FSHD, group 3, batch III). I keep it and join on `title` in
`scripts/step2_qc_exploration.py`. I didn't edit the data.

## Cross-tabulations: condition against the other variables

Paste or link the tables from `results/step1_audit/crosstab_*.csv`. For each
variable say in one sentence whether it is balanced across conditions and
whether it is technical (batch, instrument, tissue of sampling) or biological
(sex, age). A technical variable that is unbalanced across conditions is a
confounder: name it as such.

All tables: [crosstabs.md](../results/step1_audit/crosstabs.md).

| Batch | I | II | III | IV | All |
|-------|---|----|-----|----|-----|
| Control | 0 | 0 | 6 | 3 | 9 |
| FSHD | 5 | 5 | 16 | 8 | 34 |

- **Batch** (technical): not balanced, so it is a **confounder**. Batches I and
  II have 10 FSHD biopsies but no controls. It is only partly confounded with the
  condition, because batches III and IV have both (24 FSHD, 9 controls).
- **Instrument** (technical): all 43 samples were run on an Illumina HiSeq 2500,
  so it is not a confounder.
- **Tissue** (technical, tissue of sampling): it looks balanced in GEO, but only
  because every sample is just called "muscle biopsy". In the paper, the controls
  are quadriceps and the FSHD biopsies come from several leg muscles (see below).
  So the muscle is a **confounder** that this table can't show.
- **Sex** (biological): 12 women and 22 men with FSHD, but no values for the
  controls, so I can't check the balance with the GEO fields. The paper gives 6
  women and 3 men for the controls. That is 67% women, against 35% in the FSHD
  group.
- **Age** (biological): the FSHD mean is 53.6 years (range 20 to 75). GEO has no
  age for the controls, so I can't check the balance or adjust for age with its
  fields. In the paper, the controls are younger: 35 years on average (range 19
  to 56).

## What the paper says about the samples and GEO does not

Read the paper's description of the cohort and of the controls. List the
variables the paper describes that you cannot find in the GEO record.

Source: main text of Wang et al. 2019
([10.1093/hmg/ddy364](https://doi.org/10.1093/hmg/ddy364)). I haven't opened the
supplementary archive yet. The main text says that Table S1 has the demographics,
genotype, severity, muscle biopsied, and pathology and MRI scores.

- **Muscle biopsied.** The 36 FSHD biopsies come from the gastrocnemius (14),
  tibialis anterior (14), vastus lateralis (6), vastus medialis (1) and biceps
  femoris (1). GEO doesn't say which muscle each FSHD biopsy comes from. It only
  says, in free text, that the controls are quadriceps.
- **How the muscle was chosen.** The authors used the MRI to choose the FSHD
  muscles and preferred STIR-positive ones when possible. The main text doesn't
  mention any MRI for the controls.
- **Age and sex of the controls.** The main text only gives a summary (6 women,
  3 men, mean 35 years, range 19 to 56). GEO has no values for each control.
- **Family links.** The controls are unaffected spouses, parents or siblings of
  people with FSHD seen at Rochester. GEO doesn't give these links, so I can't
  tell if any control is related to an FSHD subject in this study.
- **Site and needle.** Two sites, the University of Washington and the University
  of Rochester, recruited 18 subjects each and used different needles. The
  control biopsies were banked at Rochester. GEO has no site field, but the
  `sample_id` starts with `01-` for all 9 controls and 16 FSHD biopsies, and with
  `32-` for the other 18. This prefix could be the site, but neither GEO nor the
  main text confirms it. If it is, site is another technical confounder.
- **FSHD type and severity.** There are 34 subjects with FSHD1 and 2 with FSHD2.
  The mean clinical severity score is 5 (range 0 to 9). GEO only gives the FSHD
  type as a total for the 36 subjects, and it doesn't give the severity score.

Numbers of samples:

- The study has 36 FSHD subjects: 33 have histology and 34 have RNA-seq. Of the
  34 in GEO, 32 have pathology values.
- For group 1, the paper uses 10 biopsies in the clustering but 8 in a later
  analysis. GEO also has 10, and 8 of them have a pathology score. That is
  probably why the number changes, but the paper doesn't say so.
- In GEO, 23 FSHD biopsies have `stir` > 0. The RNA-seq section of the paper also
  gives 23 STIR-positive samples.

## FAIR score

Total: 20/30 (see `fair_score.md`). The two weakest criteria and why:

- **R1 (0/2):** the GEO series record gives no licence or usage terms. The article
  says "All rights reserved", but that is about the article. It doesn't tell me
  how I can reuse the data.
- **R6 (0/2):** neither GEO nor the main text says which deposited file was used
  for which figure.

## Decisions I made

- I keep biopsy `01-0022-1` and join the counts to the metadata on `title`. It
  matches all 43 columns, and the GEO record has both names.
- I use the raw counts in steps 2 and 3, because DESeq2 needs raw counts and not
  FPKM or normalised counts.
- I treat batch as a partial technical confounder, and I will compare the designs
  with and without it in step 3. Adjusting for batch won't make up for the missing
  controls in batches I and II. It won't correct for muscle, age, sex or site
  either.
- I don't guess the missing age and sex of the controls. I report this as a limit.
- I won't use the `sample_id` prefix as the site unless I find a source that
  confirms it.
- I run the scripts in Docker (`practical/Dockerfile`: Python 3.12, packages from
  `uv.lock`), because Windows Smart App Control blocked Python or its packages on
  my computer.
