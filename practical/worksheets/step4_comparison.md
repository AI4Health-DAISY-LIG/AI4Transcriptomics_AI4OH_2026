# Step 4: comparison with the paper

_Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence._

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on:

For each biopsy, I take the difference between its log2-scale expression and the control average for each of the four biomarkers (LEUTX, KHDC1L, PRAMEF2, TRIM43), then sum the four differences.

> The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average

What you could not apply as stated, and the substitute you chose:

- The paper names DESeq2's regularized log (rlog). PyDESeq2 does not have it and I stayed in Python, so I used VST.
- The Methods excerpt says hierarchical clustering gave four groups, but gives no distance, linkage or tree-cutting rule. I used Euclidean distance, Ward linkage and a cut into four clusters. I first used complete linkage (27/34, ARI 0.688) and chose Ward (30/34, ARI 0.736) after comparing settings with the deposited groups. This is therefore not an independent reproduction of the classification.
  | Item | Paper or GEO | Me | Agree? |
  | ----------------------------------------------------- | ------------------------------------ | ------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------- |
  | Biopsies in groups 1, 2, 3 and 4 | GEO (FSHD): 10, 5, 13, 6 | FSHD: 11, 7, 10, 6 (plus 9 controls in group 1) | Partly: 30/34 same group; group 4 identical |
  | My score against the deposited score (Spearman) | Deposited score is the reference | 0.995 (n = 34) | Yes, nearly the same ranking (not necessarily the same values, my score is higher based on the `score_mine_vs_deposited.png`) |
  | Biomarker expression in the controls | No values for the controls | Score: min -0.29, median -0.29, max 1.05 (n = 9); all controls in group 1 | Unknown for the controls in the paper, but seems to be similar based on the figure 1 |
  | STIR-positive biopsies that express DUX4 targets | 23 STIR-positive; 20 expressing DUX4 | 23 STIR-positive; 19 expressing DUX4 | It's close but I have one sample that differs, probably because of the clustering results |
  | Mean score in MRI-normal and in STIR-positive muscles | 1.4/7.7 | 2.2/9.3 | Similar, but my score is based on VST that has higher values overall. |
  | Score against STIR rating (Spearman) | rs = 0.61, P < 0.001 | 0.577 (n = 34) | The correlation is lower compared to the paper. |
  | Score against pathology score (Spearman) | rs = 0.63, P < 0.001 | 0.564 (n = 32) | The correlation is lower compared to the paper. |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

The main text reports 12 Spearman correlations with P-values. No correction for multiple testing is described. With a Bonferroni threshold of 0.05/12 = 0.0042, 6 of the 9 nominally significant correlations remain. Those with P = 0.005, 0.008 and 0.017 do not. Both correlations I compare with (score vs STIR, 0.61; vs pathology, 0.63; both P < 0.001) remain.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

My results (padj < 0.05, claimed genes only):

| Contrast        | Claimed genes | Significant | Same direction as paper |
| --------------- | ------------- | ----------- | ----------------------- |
| FSHD vs control | 18            | 14          | 18                      |
| G1 vs control   | 18            | 1           | 18                      |
| G2 vs control   | 22            | 8           | 21                      |
| G3 vs control   | 22            | 22          | 22                      |
| G4 vs control   | 22            | 21          | 22                      |

| Item                                     | Paper                                                                                                         | Me                                                                     | Agree?                                                                                    |
| ---------------------------------------- | ------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------- | ----------------------------------------------------------------------------------------- |
| Samples used                             | 41                                                                                                            | 41                                                                     | Yes                                                                                       |
| Filtering                                | NA                                                                                                            | min_samples=9, min_count = 10, outliers removed ("01-0037", "32-0016") | No, based on the fact that my filtering method removed target genes from the 54-gene list |
| DE method and version                    | The paper uses DESeq2 (version not stated; R 3.4, Bioconductor 3.5) and compares FSHD groups with controls. . | VST, python 3.12.16, pydeseq2==0.5.4 see uv.lock for more details      | No                                                                                        |
| Design and covariates                    | No design formula, covariates are stated in the main text.                                                    | ~ batch + sex + site + hemoglobin_pct + neutrophil_pct + group         | NA                                                                                        |
| DUX4 target genes that differ in group 3 | 47/54                                                                                                         | 33/34                                                                  | Agree on the partial gene list that was not removed in QC step 2                          |
| DUX4 target genes that differ in group 4 | 54/54                                                                                                         | 34/34                                                                  | Agree on the partial gene list that was not removed in QC step 2                          |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data:
  - I did not recompile every score using the same methods as the paper so I don't know whether the GEO data differ or not.
  - Data from the controls are missing for a lot of variables (sex, age, scores, etc.)
- not stated anywhere, decided by me (say what you chose):
  - Filtering, DE design (covariates used and why), clustering method and hyperparameters
- stated and matching, but I could not apply it (say why).
  - The normalisation rlog is not available in Python and replaced by VST.

I did not look into the author github repository because the link to it in the paper was broken. I choose to do this exercice with only the paper and the geo series.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. Differences between the two sets other than the disease, and whether I could adjust for them with the deposited data:

- **Muscle.** Controls are quadriceps; FSHD biopsies come from four muscles. Cannot adjust (not in GEO).
- **Age.** 35 against 54 years on average. Cannot adjust (controls have no age in GEO).
- **Sex.** 67% women among controls, 34% among FSHD. **Can** adjust, by inferring it from XIST and Y genes (done).
- **Site and needle.** All controls at one site. I tested both sites.
- **Batch.** Batches I and II have no control; batch I holds 4 of 6 group 4 biopsies. Can adjust for the contrast of all FSHD but not for group 4 without losing most of its samples.
- **Relatedness.** Controls are relatives or spouses. Cannot adjust.
- **RNA quality and library preparation.** Not reported. Cannot adjust.
- **STIR-guided sampling.** FSHD biopsies are taken from muscles chosen by MRI, controls are not. The score of STIR-positive muscles is higher by construction of the sampling. Cannot adjust.
  Then take one conclusion of the paper and say how far my analysis supports it.

**Conclusion: DUX4 target expression is higher in muscles with MRI inflammation (STIR-positive).** Supported: 19 of 23 STIR-positive biopsies express the targets, the score differs between STIR-positive and MRI-normal muscles (Mann-Whitney p = 0.0013) and correlates with STIR (rho = 0.58). Limits: the biopsies were chosen using MRI, the groups were defined from the same genes, the correlation is moderate (rho = 0.58, so about a third of the rank variance), and 4 of 23 STIR-positive biopsies do not express the targets. The result does not say that DUX4 causes the inflammation. Controls play no role in this particular claim, which is why it is the least exposed to the confounding of the design. The claim "DUX4 targets are higher in FSHD than in controls" is exposed to every difference above, although DUX4 target genes are barely detectable in controls, so a sampling artefact is an unlikely explanation for those genes in particular.

## What I would ask the authors

1. Why did you not share the missing control data?
2. Why was the study not designed with blocking to reduce confounders and batch effects?
3. What covariates were used in the DESeq2 model?

## Choices I made and would defend

- Trying different DE designs helped me understand how strongly each covariate affect the results and test the stability of the prediction
- Based on the information I had, the filtering method in QC step 2 was coherent, but as I dug deeper and tested with the 54-gene list, it was clear that the authors did not use the same filtering method.
- Using inferred sex was a good idea to add in the DE design and adjust for sex differences. Sex differences, as shown on the PC2 axis, have a strong effect on the gene expression. Missing this information would probably lead to poor results.
