# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

The paper uses four genes (LEUTX, KHDC1L, PRAMEF2 and TRIM43) to calculate a DUX4 score. For each gene, it compares its expression in a biopsy with its average expression in controls. Then it adds the four differences to get one score.

What you could not apply as stated, and the substitute you chose: 

The paper uses rlog-transformed expression values. I used VST instead because PyDESeq2 does not provide the same rlog transformation. I calculated the difference between each gene's expression and its average expression in controls, then added the four values. My scores are not on exactly the same scale as the paper's, but they give almost the same ranking of the samples (Spearman = 0.996, n = 34).

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |10, 5, 13 and 6 |10, 5, 13 and 6 |Yes |
| My score against the deposited score (Spearman) |Deposited score in GEO |0.996 (n = 34) |Yes |
| Biomarker counts in the controls |Very low expression |Very low counts, with a maximum of 3 counts per biomarker |yes |
| STIR-positive biopsies classified in groups 2–4 |20/23 (87%) |20/23 (87%) |Yes |
| Mean score in MRI-normal and in STIR-positive muscles |Deposited score: 1.4 (SD 2.4) and 7.7 (SD 5.7) |Deposited score: 1.38 (SD 2.58) and 7.67 (SD 5.85). My VST-based score: 1.71 (SD 3.54) and 10.03 (SD 7.05) |Close pattern; deposited values closely match |
| Score against STIR rating (Spearman) |0.61 |0.577 |similar |
| Score against pathology score (Spearman) |0.63 |0.571 |similar |

I initially defined MRI-normal biopsies using STIR = 0 alone. However, this included one biopsy with an abnormal T1 score (STIR = 0, T1 = 3), which increased the mean deposited score. I therefore used both STIR = 0 and T1 = 0 to define MRI-normal biopsies. This gave a mean deposited score of 1.38 (SD 2.58), close to the paper's 1.4 (SD 2.4). The STIR-positive group also showed similar values to the paper. This suggests that the initial difference was mainly due to the definition of MRI-normal biopsies.

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.

I counted 11 correlations with p-values in the main text. I did not find a mention of a multiple-testing correction for these correlations.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own

The paper compared FSHD samples with controls, as well as each of the four FSHD groups with controls. It also looked separately at the two Group 1 outliers.

I did not reproduce the separate analysis of the two Group 1 outliers; my Group 1 comparison included all 10 samples.

The authors used DESeq2 for differential expression and GOSeq for enrichment analysis. They report using R 3.4 and Bioconductor 3.5. In the supplementary tables, the reported genes were selected using an adjusted p-value below 0.05 and a log2 fold-change threshold of 2.

For RNA-seq processing, the authors filtered unqualified reads, removed Illumina universal adapters using Trimmomatic 0.32, and aligned the reads to the human reference genome (hg38) using TopHat 2.1.0 and Bowtie2 2.2.6. Gene features and annotation were based on GENCODE v24.


| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used |34 FSHD and 9 controls |34 FSHD and 9 controls |yes |
| Filtering | Not clearly specified | At least 10 counts in at least 9 samples. I kept 19,258 genes out of 27,506. | Cannot compare directly |
| DE significance threshold | Adjusted p-value < 0.05 and log2 fold change threshold of 2 | Adjusted p-value < 0.05, without a minimum fold-change threshold | Different |
| DE method and version |DESeq2, R 3.4, Bioconductor 3.5 |PyDESeq2 0.5.4 |same method, different implementation |
| Design and covariates |not clear |I used batch + condition and batch + group for the main analysis |Not comparable |
| DUX4 target genes that differ in group 3 |Four biomarkers are increased |All four are significantly increased |yes |
| DUX4 target genes that differ in group 4 |Four biomarkers are increased |All four are significantly increased | yes|
| Other genes the paper highlights, and their direction |Immune and extracellular-matrix-related genes are increased; MYF5 and MYOD1 are decreased in the two outliers |All 18 highlighted genes (Figure 4: C1QA, C1QB, C2, C3, C7, CCL18, CD44, CTLA4 and TIMP1. Figure 5: CDKN1A, CIDEC, COL1A1, COL1A2, COL3A1, COMP, PLA2G2A, SAA1 and SFRP2.) are increased in the overall FSHD comparison. 13/18 are significant in G1, 4/18 in G2, 15/18 in G3 and 18/18 in G4 |in general agree |

For G1, neither of the two claimed genes was significant in my analysis (padj < 0.05), and only one showed the same direction as reported in the paper. In contrast, all four claimed genes in G3 and G4 were significant and showed the same direction as the paper.

Figures 4 and 5:

I also checked the 18 genes highlighted in Figures 4 and 5 across groups G2, G3 and G4. All 18 had positive log2 fold changes in all three groups. For 12 genes, expression increased progressively from G2 to G3 to G4. The number of significant genes also increased: 4 in G2, 15 in G3 and 18 in G4. This supports the general pattern described in the paper, although I did not perform a formal statistical trend test.

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;

. One sample is named 01-0022-1 in the count matrix but 01-0022 in the metadata. I matched the samples using their GEO titles instead, which allowed me to keep all 43 samples.
. Some control information, especially age and gender, is missing from the metadata.
. The paper's Group 1 outlier analysis uses only two samples, whereas my G1 analysis includes all 10 samples.

- not stated anywhere, decided by me (say what you chose);

. Gene filter: I chose a filtering threshold of at least 10 counts in at least 9 samples.
. I chose the design formulas for my differential-expression analysis.
. I decided to keep the two PCA outliers because I did not find enough evidence that they were poor-quality samples.
. DE threshold: I used an adjusted p-value below 0.05 to identify significant genes.

- stated and matching, but I could not apply it (say why).

. The paper uses rlog, while I used VST because it was available in my workflow.
. The paper uses DESeq2, while I used PyDESeq2 0.5.4.
. - I did not repeat the original read-level processing pipeline (Trimmomatic, TopHat/Bowtie2), because I used the gene-count matrix deposited on GEO rather than processing raw sequencing reads myself.
. I did not reproduce the complete GOSeq analysis. I used the published enrichment tables to compare the biological results.

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-The FSHD and control samples are not exactly the same apart from the disease. There are other differences that could influence gene expression.

| Difference | Could I adjust for it? |
|Age: FSHD patients were older on average than controls|Not properly, because most control ages were missing|
|Gender: the proportions of males and females were different|Not properly, because control gender information was incomplete|
|Muscle type: controls were all quadriceps, while FSHD samples came from several muscle types|Not completely, because there were no control samples from the other muscle types|
|Batch: controls were only in batches III and IV, while FSHD samples were present in all four batches|Partially. I included batch in my model, but batch and disease status are partly mixed|
|Biopsy selection: FSHD biopsies were selected according to MRI findings|Not completely, because this is related to how the samples were selected|
|Family relation: controls are spouses, parents or siblings of patients|Not adjustable because no link between samples in GEO|


Then take one conclusion of the paper and say how far your analysis supports it.

The paper suggests that muscles with MRI abnormalities are more likely to show DUX4 activity. My results support this. Out of 23 STIR-positive biopsies, 20 (87%) belonged to groups 2–4, which are associated with DUX4 target expression. My biomarker score was also correlated with STIR rating (Spearman = 0.577), close to the paper's result of 0.61. This suggests a similar relationship between STIR abnormalities and DUX4 target expression, although it does not prove that one causes the other.

## What I would ask the authors

Three questions at most.

1. What gene-filtering threshold and DESeq2 design formula (with or without batch adjustment) did you use for the differential-expression analysis?
2. Were the p-values of the Spearman correlations corrected for multiple testing?
3. Could you clarify the exact steps used to calculate the four-gene biomarker score, including the normalization method and how the control expression was used?

## Choices I made and would defend

-I kept genes with at least 10 counts in at least 9 samples to remove genes with very low expression.
-I kept the two PCA outliers because I did not find clear evidence that they were technical problems.
-I used batch adjustment in my main analysis because the samples came from different batches. I also kept the unadjusted results to see how much the results changed.
-I used VST instead of rlog because it was available in PyDESeq2.
-I kept all 10 samples in Group 1 rather than removing the two outliers.
-I used the published tables to compare my results with the paper, while keeping in mind that some comparisons used different samples.
-I was careful not to consider the four biomarkers in G3 and G4 as independent validation, since they were used to define the groups.
