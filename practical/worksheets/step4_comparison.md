# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

I relied on 2 sentences from the paper methods: "Using DESeq2’s regularized log2 scaling on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4."; "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

From this paragraph, I understood that they used regularized log transformation. First the logarithmic transformation is applied then the average for the control group for each biomarker gene expression was computed, then the diffrence between each sample biomarker and the control average was computed for each biomarker, then the sum of the log difference of the 4 biomarkers = biomarker score for each FSHD sample. 

What you could not apply as stated, and the substitute you chose: rlog, substitute variance-stabilizing transformation (VST) (ref: Love, M.I., Huber, W. & Anders, S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 15, 550 (2014). https://doi.org/10.1186/s13059-014-0550-8)

| Item | Paper or GEO | Me | Agree? |      ( I used excel to answer some questions)
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |10,5,13,6 | 9,5,13,6|NO |
| My score against the deposited score (Spearman) | |0.997 | YES|
| Biomarker expression in the controls |either not detected or expressed at extremely low levels | Median -0.30   [-0.30;1.12]|YES |
| STIR-positive biopsies that express DUX4 targets |20 out of 23 (87%)  |20 out of 22 (91%) |YES |
| Mean score in MRI-normal and in STIR-positive muscles |1.4 (SD 2.4) vs 7.7 (SD 5.7) | 1.4 (SD 2.6) VS 7.99 (SD 5.78)| YES|
| Score against STIR rating (Spearman) |0.61 | 0.606|YES |
| Score against pathology score (Spearman) |0.63 | 0.571| YES|

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
12 correlations with p-values reported, no multiple testing correction reported.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | all 43 | I excluded 32-0016 so 42 samples| NO |
| Filtering |not clear in the paper if any filter is applied (I didn't check their R code) | No filter for DE| can't say |
| DE method and version |DESeq2 no version specified |PyDESEQ2  | |
| Design and covariates | Condition | condition + batch| no|
| DUX4 target genes that differ in group 3 |47/54 (upregulated)|46/54 (upregulated)| yes|
| DUX4 target genes that differ in group 4 |54/54 (upregulated)|52/54 (upregulated)  | yes|
| Other genes the paper highlights, and their direction | | | |  DETAILED BELOW

DUX4 target Genes that are significantly upregulated in group 3 vs controls (taken from supplement. table S8)
CCNA1
PRAMEF5
PRAMEF6
PRAMEF15
PRAMEF9
KHDC1L
PRAMEF2
PRAMEF4
PRAMEF11
RP11-554D14.4
PRAMEF1
SLC34A2
MBD3L2
ZSCAN4
HNRNPCL1
TRIM49
TRIM43
TRIM43B
MBD3L3
MBD3L4
PRAMEF14
MBD3L5
PRAMEF12
LEUTX
TRIM49C
RFPL2
PRAMEF8
TRIM53AP
RFPL4B
PRAMEF7
RP11-432M8.17
PRAMEF19
TRIM53BP
PRAMEF17
TRIM51BP
TRIM51EP
PRAMEF18
PRAMEF10
TRIM51
KHDC1P1
PRAMEF13
TPRX1
ZNF280A
TRIM49B
ALPPL2
KLF17
KDM4E

DUX4 genes significantly upregulated in group 4 vs controls (taken from supplement. table 10)
CCNA1
PRAMEF5
PRAMEF6
PRAMEF9
PRAMEF15
PRAMEF11
PRAMEF4
MBD3L2
MBD3L3
MBD3L4
MBD3L5
SLC34A2
KHDC1L
TRIM49
TRIM49C
TRIM43
PRAMEF8
TRIM43B
PRAMEF2
PRAMEF12
LEUTX
ZSCAN4
RFPL4B
RP11-554D14.4
TRIM53AP
PRAMEF7
HNRNPCL1
PRAMEF14
TRIM53BP
TRIM49B
RP11-432M8.17
PRAMEF1
TRIM51BP
TRIM51EP
TRIM51
RFPL2
RP11-432M8.11
PRAMEF18
PRAMEF13
KHDC1P1
KDM4E
PRAMEF10
TPRX1
TRIM51CP
ZNF280A
RP11-432M8.9
TRIM53CP
PRAMEF17
ALPPL2
DUXA
PRAMEF19
C1DP2
ZNF705G
KLF17

DUX4 genes significantly upregulated in group 3 vs controls (my results)
CCNA1
PRAMEF5
PRAMEF6
PRAMEF9
PRAMEF15
PRAMEF11
PRAMEF4
MBD3L2
MBD3L3
MBD3L4
MBD3L5
SLC34A2
KHDC1L
TRIM49
TRIM49C
TRIM43
PRAMEF8
TRIM43B
PRAMEF2
PRAMEF12
LEUTX
ZSCAN4
RFPL4B
RP11-554D14.4
TRIM53AP
PRAMEF7
HNRNPCL1
PRAMEF14
TRIM53BP
TRIM49B
RP11-432M8.17
PRAMEF1
TRIM51BP
TRIM51EP
TRIM51
RFPL2
PRAMEF18
PRAMEF13
KHDC1P1
KDM4E
PRAMEF10
TPRX1
ZNF280A
PRAMEF17
ALPPL2
PRAMEF19

DUX4 genes significantly upregulated in group 4 vs controls (my results)
PRAMEF5
PRAMEF6
PRAMEF9
KHDC1L
CCNA1
PRAMEF15
PRAMEF11
SLC34A2
PRAMEF4
RP11-554D14.4
MBD3L2
LEUTX
MBD3L3
TRIM49
MBD3L4
MBD3L5
ZSCAN4
HNRNPCL1
PRAMEF2
PRAMEF1
TRIM49C
RP11-432M8.17
PRAMEF14
TRIM53AP
RFPL2
TRIM53BP
TRIM49B
TRIM43B
TRIM43
TRIM51
TRIM51BP
TRIM51EP
PRAMEF10
PRAMEF13
PRAMEF18
ZNF280A
PRAMEF12
PRAMEF17
PRAMEF19
RFPL4B
KHDC1P1
TPRX1
PRAMEF8
RP11-432M8.9
TRIM53CP
PRAMEF7
DUXA
RP11-432M8.11
TRIM51CP
KDM4E
ALPPL2
ZNF705G

Other genes the paper highlights and their direction:
MYF5 downregulated (group 1 outliers vs controls) from Results section and table S4 
MyoD downregulated (group 1 outliers vs controls) from Results section and table S4
Muscle structural genes downregulated (group 1 outliers vs controls) from Results section and table S4
Extracellular matrix, immune and inflammatory response genes upregulated (group 1 outliers vs controls) from Results section and table S4
Complement pathway C1QA C1QB C2 C3 C7 Upregulated (group1 outliers vs controls and progressively in group 2,3,4 vs controls) from figure 4
Other immune/inflammation genes such as CCL18, CD44, CTLA4, TIMP1 Upregulated (group1 outliers vs controls and progressively in group 2,3,4 vs controls) from figure 4 
A subset of Extracellular matrix genes such as COL1A1, COL1A2, COL3A1, COMP	Upregulated (group1 outliers vs controls and progressively in group 2,3,4 vs controls) from figure 5 
Other genes such as CDKN1A, CIDEC, PLA2G2A, SAA1, SFRP2 Upregulated (group1 outliers vs controls and progressively in group 2,3,4 vs controls) from figure 5 
Negative regulation of cell death, pathways enriched (group 3 vs controls) from results section and table S7 S8
The inflammatory response, immune process, extracellular structure matrix and negative regulation of cell death, pathways enriched (group 4 vs controls) from results section and Table S9 and S10. 


## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data;
- not stated anywhere, decided by me (say what you chose);
- stated and matching, but I could not apply it (say why).

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-

Then take one conclusion of the paper and say how far your analysis supports it.

## What I would ask the authors

Three questions at most.

## Choices I made and would defend

- Correct for batch effect
- Remove 32-0016
- 

