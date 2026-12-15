# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: For each biopsy, the authors subtract the mean transformed expression in the controls from that biopsy’s transformed expression for each of the four biomarkers: LEUTX, KHDC1L, TRIM43 and PRAMEF2. They then sum the four differences.
What you could not apply as stated, and the substitute you chose: I used log₂(CPM + 1) as a substitute for DESeq2’s rlog in my Python workflow. I calculated library sizes from the full deposited count matrix and kept the same four genes, control centring and summation rule. Adding 1 before the log transformation allows zero counts to be included and keeps very small CPM values close to zero. This can affect how much lowly expressed genes contribute to the four-gene score. The high Spearman correlation with the GEO score (ρ = 0.991) indicates agreement in sample ranking. Agreement in absolute score values would require a separate assessment.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |10, 5, 13 and 6 |10, 5, 13 and 6 using GEO rnaseq.rank |Yes. I reused the deposited group assignments. |
| My score against the deposited score (Spearman) |GEO rnaseq.score as reference |ρ = 0.991, n = 34| Agreement in rank. The numerical scales differ. |
| Biomarker expression in the controls | Most candidate biomarkers had zero reads. Where detected, expression was very low. | PRAMEF2 was undetected in all 9 controls. LEUTX and TRIM43 were each detected in 1/9 controls, with maxima of 1 and 3 raw counts, respectively. KHDC1L was detected in 2/9 controls, with a maximum of 2 raw counts. The reconstructed scores were close to zero in the controls. | Yes, qualitatively. The paper reports expression in RPKM, and I checked raw counts. |
| STIR-positive biopsies that express DUX4 targets |20/23 (87%), using groups 2–4 as the definition|20/23 (87%) using STIR > 0 and the deposited RNA-seq groups 2–4 |Yes, the counts match using the same group definition|
| Mean score in MRI-normal and in STIR-positive muscles |MRI-normal: 1.4 (SD 2.4). STIR+: 7.7 (SD 5.7)|MRI-normal (STIR = 0, T1 = 0): 0.304 (SD 0.777, n = 10). STIR+: 3.667 (SD 3.977, n = 23)|Same direction: the mean was higher in STIR+ biopsies. The absolute scores differ|
| Score against STIR rating (Spearman) |ρ = 0.61 |ρ = 0.603, n = 34 |Yes, similar direction and magnitude|
| Score against pathology score (Spearman) |ρ = 0.63 |	ρ = 0.585, n = 32 |Same direction and similar magnitude|

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

I counted 11 Spearman correlations with p-values in the main Results text: four in the section on MRI and pathology, and seven in the section on RNA-seq, MRI and pathology. The latter includes one correlation with pathology and six with MRI measures. I did not find a stated multiple-comparison correction for these correlations in the Methods or Results. This count excludes additional correlations shown only in the supplement.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used |34 FSHD biopsies and 9 controls. The reported RNA-seq groups contain 10, 5, 13 and 6 FSHD biopsies|Same totals and group sizes from GEO. I ran each subgroup against controls and added an overall FSHD-versus-control contrast|Yes for sample counts and subgroup contrasts. The pooled contrast is an additional analysis|
| Filtering |The authors’ R preprocessing code retains genes with more than 20 total counts after sample selection. I did not verify whether the same gene set was used for every published contrast|Main filter: ≥10 counts in ≥9 samples. It retained 19,258 genes. Applying the R rule to the deposited matrix retained all 27,506 genes|Different rules|
| DE method and version |DESeq2 in R 3.4 and Bioconductor 3.5. I did not verify the exact DESeq2 package version or the significance cutoff used for each reported contrast|PyDESeq2 0.5.4, with padj < 0.05 and no additional absolute log₂ fold-change cutoff|Related methods. The exact implementation and published cutoffs were not matched|
| Design and covariates |The paper reports subgroup-versus-control comparisons. I could not verify the full design formula or batch handling for each contrast|~ batch + group for subgroup comparisons and ~ batch + condition for the overall comparison. I also ran unadjusted models|Same subgroup contrasts. Exact design agreement is unverified|
| DUX4 target genes that differ in group 3 |47 of 54 candidate targets were differentially expressed|All four biomarkers checked were significantly upregulated in adjusted G3 vs. controls: KHDC1L (+6.27), PRAMEF2 (+7.16), TRIM43 (+5.94) and LEUTX (+4.72) on the log₂ scale. All had padj < 0.05|Agrees for the four markers checked. I did not verify the full 54-gene result|
| DUX4 target genes that differ in group 4 |54 of 54 candidate targets were differentially expressed|4 of 4 selected biomarkers were significantly upregulated: LEUTX, KHDC1L, TRIM43 and PRAMEF2|Agrees for the four checked genes. The complete 54-gene result was not verified|
| Other genes the paper highlights, and their direction |Figure 4 shows higher expression of C1QA, C1QB and C3 in G4 than in controls|All three were significantly upregulated in adjusted G4 vs. controls, with log₂ fold changes of +3.73, +4.10 and +2.97|Yes for direction in the three selected genes|

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
The Methods print the GEO accession as GSExxxxx. I used the actual series, GSE115650, which links back to the paper.
- not stated anywhere, decided by me (say what you chose);
I could not verify the exact expression matrix and feature selection used for Figure 3, or the full DE design for each published contrast. I documented my PCA settings and compared DE models with and without batch.
- stated and matching, but I could not apply it (say why).
The paper describes rlog for the biomarker analysis. I kept the four markers and the control-centred sum, and substituted log₂(CPM + 1) in my Python workflow.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

| Difference besides disease status | Could I adjust with the deposited data? |
|---|---|
| Sequencing batch differed across conditions. | Yes. The metadata include batch, and batches III and IV contain both groups. |
| Muscle sampled. All controls came from the quadriceps, while FSHD biopsies came from several muscles. | No, from the GEO fields used here. The tissue field only identifies a muscle biopsy. |
| Age and sex distributions differed between the cohorts described in the paper. | No. Individual age and sex were missing for all nine controls in the GEO metadata. |
| Recruitment and possible relatedness. Controls were recruited in Rochester and included unaffected relatives or spouses. | No. I did not have sample-level recruitment information or links between related participants in the metadata I used. |

Then take one conclusion of the paper and say how far your analysis supports it.

## What I would ask the authors

Which transformed expression matrix, samples and gene set were used for the PCA in Figure 3?
What DESeq2 version, design formula and significance criteria were used for each subgroup contrast?
Which individual biopsy IDs were included in each MRI category in Figure 2?

## Choices I made and would defend

-I used log₂(CPM + 1) to calculate a comparable four-gene score and checked rank agreement because the score scales differed. I used the batch-adjusted model as the main DE analysis because batch and condition were unevenly distributed. For the paper comparison, I included three complement genes alongside the four DUX4 biomarkers to check whether agreement extended beyond the genes used to define G4.
As a sensitivity analysis, I recalculated the four-gene biomarker score using VST on the same 43 biopsies, with the same four genes and the same control-centering procedure. Both methods closely reproduced the GEO score ranking (Spearman’s ρ = 0.991 for logCPM and 0.996 for VST, n = 34). The group medians increased from G1 to G4 with both methods. With logCPM, one of the 50 G1–G2 sample pairs was out of order. With VST, every G2 score exceeded every G1 score. Correlations with STIR and pathology were slightly higher for logCPM. Because VST changes both normalization and transformation, this comparison cannot isolate the effect of the logCPM pseudocount.
