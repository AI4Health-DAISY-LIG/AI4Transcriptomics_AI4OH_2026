# Step 3: differential expression with PyDESeq2

_Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence._

## Design

Input matrix (which file, which filter):
`counts_filtered.csv` (from Step 2) with outliers `32-0016` and `01-0037` removed (41 samples: 9 Controls, 32 FSHD across G1–G4; 19,258 genes).

Design formula:
Primary model (condition): `~ batch + sex + site + condition`
Primary model (subgroups): `~ batch + sex + site + group`

Sensitivity models (13), compared with the primary model unless stated:

- Removing a term: `no_batch`, `no_site`
- Adding blood proxies: `with_hemo`, `with_neutro`, `with_blood` (both), `no_site_with_blood`
- Changing the samples: `batch_III_IV`, `without_32-0014`, `with_outliers`
- Site 01 only: `site01`, `site01_with_hemo`, `site01_with_neutro`, `site01_with_blood` (compared with `site01`)

Covariates included and why, or why not:

- **`sex` (`infer_gender`):** Top driver of PC2 in Step 2 ($\eta^2 = 0.51, p = 1.35 \times 10^{-7}$), with little association with PC1 ($\eta^2 = 0.058$).
- **`batch`:** Major source of variance (PC1 $\eta^2 = 0.39$, PC2 $\eta^2 = 0.16$), included to account for batch/library-depth effects.
- **`site`:** Available for all 41 samples (PC1 $\eta^2 = 0.21, p = 0.0027$), included to adjust for collection-site variation. It has a large influence on the number of significant genes (FSHD vs Control: 824 with `site`, 1,992 without), but no gene significant in both models changes direction.
- **`hemoglobin_pct` & `neutrophil_pct` (not in the primary model):** Tested as proxies for blood contamination. Adding both changes fold changes very little (`lfc_spearman` 0.958–0.997, median effect ratio 0.946–1.004), so the simpler model was kept. The number of significant genes does change (e.g. G2: 318 to 497).

Covariates you wanted and could not include, and why:

- **`age`:** Missing for all 9 control samples, so it cannot be estimated in the full cohort. Within FSHD cases, `age` explained very little global variance (PC1 $R^2 = 0.0035, p = 0.75$; PC2 $R^2 = 0.0077, p = 0.63$).
- **Disease severity and imaging metrics (`fat.fraction`, `inflam`, `path.score`, `rnaseq.score`, `rnaseq.rank`, `stir`, `t1`, `active`):** Missing for controls and strongly associated with disease severity (PC1 $R^2 / \eta^2 = 0.21\text{–}0.66$). Including them would drop the controls or remove the signal of interest.

## Results

run: primary, samples: 41, genes: 19258\
design: `~ batch + sex + site + condition` (FSHD vs Control) and `~ batch + sex + site + group` (subgroups)

Number of samples per group:\
Control=9, FSHD=32 (total 41).\
By group: Control=9, G1=8, G2=5, G3=13, G4=6.

| Comparison         | Genes tested | padj < 0.05 | of which up | of which down |
| ------------------ | ------------ | ----------- | ----------- | ------------- |
| FSHD vs Control    | 19258        | 824         | 747         | 77            |
| Group 1 vs Control | 19258        | 16          | 16          | 0             |
| Group 2 vs Control | 19258        | 318         | 290         | 28            |
| Group 3 vs Control | 19258        | 1973        | 1604        | 369           |
| Group 4 vs Control | 19258        | 6822        | 3897        | 2925          |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for FSHD vs Control, with log2 fold change:

| Rank | Gene Symbol | ENSG ID            | Log2FC | Padj     | Note                                             |
| ---- | ----------- | ------------------ | ------ | -------- | ------------------------------------------------ |
| 1    | COMP        | ENSG00000105664.10 | 7.05   | 7.55e-08 | Cartilage oligomeric matrix protein; ECM.        |
| 2    | TNMD        | ENSG00000000005.5  | 5.64   | 1.76e-06 | Tenomodulin; tendon-associated glycoprotein.     |
| 3    | SPP1        | ENSG00000118785.13 | 6.40   | 6.20e-06 | Osteopontin; inflammation and tissue remodeling. |
| 4    | TNC         | ENSG00000041982.15 | 3.62   | 6.42e-06 | Tenascin C; ECM glycoprotein induced by injury.  |
| 5    | CTGF        | ENSG00000118523.5  | 2.30   | 1.27e-05 | CCN2; profibrotic mediator.                      |
| 6    | EGR1        | ENSG00000120738.7  | 3.45   | 1.40e-05 | Immediate-early stress transcription factor.     |
| 7    | CDKN1A      | ENSG00000124762.13 | 3.23   | 3.34e-05 | p21; cell cycle arrest and stress.               |
| 8    | PRG4        | ENSG00000116690.12 | 4.29   | 3.54e-05 | Lubricin; ECM and joint proteoglycan.            |
| 9    | EGR2        | ENSG00000122877.13 | 3.09   | 4.85e-05 | Immediate-early transcription factor.            |
| 10   | IGSF1       | ENSG00000147255.18 | 2.87   | 6.28e-05 | Immunoglobulin superfamily membrane protein.     |

_Observation:_ The top hits are mainly **ECM/fibrotic remodeling** (COMP, TNMD, TNC, CTGF, PRG4) and **stress or cell-cycle** genes (EGR1, EGR2, CDKN1A), with SPP1 as an inflammation-related marker. No canonical DUX4 target is in the top 10. A possible explanation is that DUX4 target activation is concentrated in some subgroups and is diluted in the pooled FSHD comparison.

## Check

### Describe the p-value histogram

Each p-value histogram shows a peak near 0 (differential expression signal) followed by a roughly uniform distribution toward 1. The peak is smallest in Group 1 vs Control and largest in Group 4 vs Control.

### Run the analysis with and without batch in the design

| Contrast            | Sig. (with batch) | Sig. (without batch) | Up (with / without) | Down (with / without) | Change from adding batch |
| :------------------ | :---------------- | :------------------- | :------------------ | :-------------------- | :----------------------- |
| **FSHD vs Control** | 824               | 577                  | 747 / 526           | 77 / 51               | +247 (+42.8%)            |
| **G1 vs Control**   | 16                | 2                    | 16 / 2              | 0 / 0                 | +14 (+700%)              |
| **G2 vs Control**   | 318               | 414                  | 290 / 365           | 28 / 49               | -96 (-23.2%)             |
| **G3 vs Control**   | 1,973             | 2,926                | 1,604 / 2,335       | 369 / 591             | -953 (-32.6%)            |
| **G4 vs Control**   | 6,822             | 8,255                | 3,897 / 4,539       | 2,925 / 3,716         | -1,433 (-17.4%)          |

Adding `batch` changes the number of significant genes in opposite directions:

- **FSHD vs Control and G1:** more significant genes with `batch`, consistent with `batch` absorbing residual variance.
- **G2 to G4:** fewer significant genes with `batch`. This may reflect overlap between batch and disease group, but the counts alone do not show that the lost genes are false positives.

No gene significant in both models changes direction (`lfc_spearman` 0.944–0.981).

### Group 1 vs control analysis

Under `~ batch + sex + site + group` (9 controls vs 8 G1), **16 genes** have padj < 0.05, all upregulated (824 genes in the pooled FSHD vs Control comparison):

_MTND6P4_ ($\log_2\text{FC} = 4.73$, padj 0.0031), _TNC_ (2.71, 0.0031), _COMP_ (5.26, 0.0045), _EGR1_ (2.84, 0.0095), _PRG4_ (3.93, 0.0126), _TNMD_ (4.48, 0.0126), _SERP2_ (1.55, 0.0126), _EGR2_ (2.56, 0.0204), _KERA_ (4.98, 0.0255), _CTGF_ (1.83, 0.0335), _NR4A2_ (2.40, 0.0338), _TCEAL7_ (1.89, 0.0391), _FOS_ (3.10, 0.0423), _RP11-259G18.3_ (6.64, 0.0439), _EPB41L3_ (1.32, 0.0472), _CDKN1A_ (2.53, 0.0496).

**Robustness across sensitivity analyses:**

- No gene significant in both a sensitivity run and its reference reverses direction, and all top 100 reference genes keep the same direction.
- Fold changes are fairly stable (`lfc_spearman` 0.756–0.967, median effect ratio 0.874–1.146 against the primary model). The lowest correlations are in the site 01 runs, which have only 4 G1 samples.
- The **list of significant genes is not stable**: G1 counts range from 2 (`no_batch`) to 146 (`batch_III_IV`). Of the 16 primary genes, 2 remain significant in `no_batch`, 10 in `no_site`, 14 in `without_32-0014`, 15 in `with_outliers` and 16 in `batch_III_IV`.

**Biological and technical interpretation:**

- The G1 genes suggest early extracellular matrix remodeling (_COMP_, _TNC_, _CTGF_, _PRG4_) and a stress or immediate-early response (_EGR1_, _EGR2_, _FOS_, _NR4A2_). This is a hypothesis given the small number of genes and their sensitivity to the model.
- Non-disease factors that may contribute:
  1. **Biopsy location:** proximity to fascia or tendon can enrich for tendon and ECM transcripts (_KERA_, _TNMD_, _COMP_, _PRG4_).
  2. **Biopsy handling:** excision stress and delay before freezing can induce immediate-early genes (_EGR1_, _EGR2_, _FOS_, _NR4A2_).
  3. **Physical activity before biopsy:** exercise can raise immediate-early and matrix-turnover transcripts.
  4. **Unmodeled covariates:** age, habitual activity or medication.

## Decisions I made

- **Primary design `~ batch + sex + site + condition` (or `+ group`):** adjusts for the main technical and demographic sources of variance. Blood proxies were left to sensitivity runs because they change fold changes very little.
- **Excluded outliers `32-0016` and `01-0037` (from Step 2):** in the `with_outliers` run, fold-change ranking stays similar (`lfc_spearman` 0.919–0.998) with no direction reversals, but far fewer genes are significant in some contrasts (G3: 1,973 to 301).
- **Tested both pooled (`condition`) and severity-stratified (`group`) contrasts:** the number of significant genes rises from G1 to G4 (16, 318, 1,973, 6,822), which the pooled comparison does not show.
- **Based conclusions on direction and effect size across models:** across 13 sensitivity runs there are no direction reversals among shared significant genes. Significance counts depend strongly on the model (G3: 301 to 4,013), so individual genes near the threshold should be interpreted with caution.
