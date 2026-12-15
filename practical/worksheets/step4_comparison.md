# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

The authors used four DUX4 target genes: LEUTX, KHDC1L, PRAMEF2 and TRIM43. For each biopsy, they took the expression difference from the control average on the log2 scale for each biomarker and added the four differences.

The sentence I relied on was “The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average.” (Wang et al., 2019, p. 484)

What you could not apply as stated, and the substitute you chose: 

The Methods describe DESeq2's regularized log transformation (`rlog`) for the biomarker analysis. I used the variance stabilizing transformation (VST) in PyDESeq2 as a substitute. The script reported a parametric VST fit. For each of the four genes, I subtracted the mean transformed expression across the nine controls and summed the four centred values for each biopsy.


| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | G1 = 10, G2 = 5, G3 = 13, G4 = 6. | I used the GEO group labels, so the counts were the same. My median scores for G1–G4 were 0.37, 2.56, 9.41 and 19.58. | Yes. The scores increased across the four groups. |
| My score against the deposited score (Spearman) | GEO provides scores for the 34 FSHD samples. | ρ = 0.996, n = 34. My scores were generally higher at the upper end of the plot. | Yes for the ranking. The numerical scales differed. |
| Biomarker expression in the controls | The biomarkers had zero or very low expression in controls, below 0.1 RPKM. | My control scores ranged from −0.32 to 1.19, with a median of −0.32. The mean was zero because I centred the scores on the controls. | The control scores were low. My transformed score cannot directly verify the RPKM value. |
| STIR-positive biopsies that express DUX4 targets | 20/23 (87%) were in G2–G4. The paper reported 91% after excluding `32-0016`. | My current output does not give the count by STIR status and deposited group. | Not assessed. |
| Mean score in MRI-normal and in STIR-positive muscles | MRI-normal: 1.4 (SD 2.4). STIR-positive: 7.7 (SD 5.7). | My current output gives medians by RNA-seq group. I did not calculate the means by MRI status. | Not assessed. |
| Score against STIR rating (Spearman) | ρ = 0.61, p < 0.001. | ρ = 0.577, n = 34. | Yes. The association was positive and similar in magnitude. |
| Score against pathology score (Spearman) | ρ = 0.63, p < 0.001. | ρ = 0.571, n = 32. | Yes for the positive direction. My correlation was lower. |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

-I counted 11 Spearman correlations with p-values in the main Results text. Four were in the MRI–pathology section and seven were in the RNA-seq section. The paper refers to Supplementary Figure S7 for the full set. I did not find a statement in the main text about correction for multiple comparisons.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.
- The paper compared FSHD groups with controls using DESeq2 and used GOSeq for pathway analysis. The Methods report R 3.4 and Bioconductor 3.5. I used PyDESeq2 for all FSHD samples vs controls and for G1–G4 vs controls, with `padj < 0.05`.


| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD biopsies and 9 controls. Figures 4 and 5 highlight two G1 biopsies. | 34 FSHD biopsies and 9 controls. My G1 contrast included all 10 G1 biopsies. | Same overall sample counts. The focused two-biopsy comparison used a different subset. |
| Filtering | The Methods describe read filtering, trimming and alignment. They do not give a minimum gene-count threshold for DE. | I kept genes with at least 10 raw counts in at least 9 samples. This kept 19,258 genes, including all four biomarkers. | No threshold was available for direct comparison. |
| DE method and version | R DESeq2, with R 3.4 and Bioconductor 3.5 reported. The Methods do not give the exact DESeq2 version or an explicit DE significance cutoff. | PyDESeq2 on filtered raw counts, using `padj < 0.05`. My run log does not show the installed PyDESeq2 version. | Related methods with different implementations. |
| Design and covariates | FSHD groups were compared with controls. The exact DE formula and covariates are not specified in the Methods. | I used `~ batch + condition` and `~ batch + group`. I also ran `~ condition` and `~ group` to check the effect of batch. | The group contrasts are comparable. The exact model could not be checked. |
| DUX4 target genes that differ in group 3 | 47/54 candidate DUX4 targets were differentially expressed. | All four biomarkers were upregulated and significant in G3. I only checked these four from the 54-gene panel. | Yes for the four biomarkers checked. I did not assess the full 47/54 result. |
| DUX4 target genes that differ in group 4 | 54/54 candidate DUX4 targets were differentially expressed. | All four biomarkers were upregulated and significant in G4. I only checked these four from the 54-gene panel. | Yes for the four biomarkers checked. I did not assess the full 54/54 result. |
| Other genes the paper highlights, and their direction | Figures 4 and 5 show higher expression for selected genes such as C1QA, CCL18, COL1A1 and COMP. | All 18 highlighted genes had positive log2 fold changes in my five contrasts. In G1, 13/18 were significant. For example, CCL18 was significant (`padj = 0.0101`), while C1QA had a positive fold change with `padj = 0.0554`. | Direction agreed for the selected genes. Statistical significance varied across groups. |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data; The Methods show `GSExxxxx`, while the GEO accession I used was `GSE115650`. The paper distinguishes biopsy muscle types, but the GEO tissue field I used says `muscle biopsy` and does not identify the specific muscle.
- not stated anywhere, decided by me (say what you chose); I could not find the gene filter, exact DE formula or DE significance cutoff in the Methods. I chose at least 10 counts in at least 9 samples, included batch in the main model and used `padj < 0.05`.
- stated and matching, but I could not apply it (say why); The paper describes DESeq2's `rlog` for the biomarker analysis. I used PyDESeq2's VST and kept the same principle of subtracting the control mean for each gene before summing.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- Muscle sampled: All controls were from quadriceps. The FSHD biopsies came from several muscles. I could not adjust for the specific muscle using the GEO tissue field.
- Sequencing batch: Controls were only in batches III and IV, while FSHD samples were in all four batches. I included batch in the model. Direct within-batch comparisons were possible in batches III and IV.
- Age and sex: Both were missing for all nine controls, so I could not adjust for them.
- Biopsy composition: The proportions of muscle, fat and connective tissue could differ across biopsies. The available measurements did not let me adjust for tissue composition across both conditions.

Then take one conclusion of the paper and say how far your analysis supports it.

My results support the paper's finding that higher STIR ratings are associated with higher DUX4 scores in FSHD biopsies. I found a positive correlation of ρ = 0.577 across 34 biopsies, close to the paper's ρ = 0.61. 

## What I would ask the authors

Three questions at most.

## What I would ask the authors

1. Did you use specific score cutoffs to assign biopsies to G1–G4, or did the groups come directly from hierarchical clustering?

2. Which expression matrix did you use to calculate the DUX4 score, and how did you calculate the control average for each gene?

3. For the genes highlighted in Figures 4 and 5, did you formally test the two G1 biopsies against controls, or were they selected based on their expression patterns?


## Choices I made and would defend

- I kept all 43 biopsies and used the group labels deposited in GEO.
- I used VST and centred each biomarker on the control average. I used Spearman correlation to compare my scores with the deposited scores because I wanted to check whether the samples had a similar ranking.
- I adjusted for batch in the main DE model and ran a second model without batch to see how much the results depended on that choice.
- I compared direction and significance separately. Some genes changed in the direction shown in the paper even when their adjusted p-values were above 0.05.