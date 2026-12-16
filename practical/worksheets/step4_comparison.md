# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 

I relied on 2 sentences from the paper methods: "Using DESeq2’s regularized log2 scaling on the biomarkers, the hierarchical clustering classified the RNA-seq samples into four categories, labeled group 1 to 4."; "The FSHD score is evaluated by taking the sum of the four biomarkers’ log2 difference from the control average."

From this paragraph, I understood that they used regularized log transformation. First the logarithmic transformation is applied then the average for the control group for each biomarker gene expression was computed, then the diffrence between each sample biomarker and the control average was computed for each biomarker, then the sum of the log difference of the 4 biomarkers = biomarker score for each FSHD sample. 

What you could not apply as stated, and the substitute you chose: 
rlog not available, substitute variance-stabilizing transformation (VST) (ref: Love, M.I., Huber, W. & Anders, S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 15, 550 (2014). https://doi.org/10.1186/s13059-014-0550-8)

| Item | Paper or GEO | Me | Agree? |      ( I used excel to answer some questions)
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 |10,5,13,6 | 9,5,13,6| NO |
| My score against the deposited score (Spearman) | |0.997 | YES|
| Biomarker expression in the controls |either not detected or expressed at extremely low levels | Median -0.30   [-0.30;1.12]|YES |
| STIR-positive biopsies that express DUX4 targets |20 out of 23 (87%)  |20 out of 22 (91%) |YES |
| Mean score in MRI-normal and in STIR-positive muscles |1.4 (SD 2.4) vs 7.7 (SD 5.7) | 1.6 (SD 3.4) VS 10.1 (SD 6.7)| Value NO, Direction YES|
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
| Filtering |not clear in the paper if any filter is applied (I didn't check their R code) | No filter for DE| can't Decide |
| DE method and version |DESeq2 no version specified |PyDESEQ2 Version: 0.7.0 | |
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

-Several important sociodemographical variables (potential confounders) were stated in the paper Results but not found in the deposited data such as age and gender of controls and parental relationships.
-Several clinical variables for FSHD patients were stated in table S1 or paper such as FSHD type, Genotype, CSS, Muscle biopsied, histological features such as fibre size variability but not found in the deposited data
"genetically confirmed FSHD1 or 2" an inclusion criterion from the methods that I can't find in deposited data.
-Several clinical variables were not stated anywhere for the controls to make fair comparison with cases (Just kept as confounders) => they don't really affect reproduction of paper; just potential confounders
-Several technical variables such as site and needle technique, were stated in paper but not found in deposited data (I kept them as confounders)
-The authors did not deposit any MRI image, or histopathological image, or clinical value for strength and function of muscles as stated in the paper 
-"quantitative strength measurement of muscles selected for biopsy using a hand-held dynamometer " stated in the paper but not found in deposited data
-fat-saturated T2 stated in the paper methods but not found in results nor in deposited data
-Quantitative DIXON fat/water maps stated in the paper methods but not found in results nor in deposited data
-"Biopsy specimens (75 to 150 mg) were divided into three aliquots" stated in the paper methods but not found in deposited data nor in paper results.
-"A pathologic severity score is determined for each biopsy based on a 12-point scale giving a 0–3 score to each of the four major histologic features: variability in fiber size, percent of centrally located nuclei, interstitial fibrosis and muscle fiber necrosis/regeneration/inflammation." stated in methods but I couldn't find these 4 subscore histological measures.
-"Histopathologic changes included increased variability in fiber size observed in 97% (32/33), fibrosis observed in 67% (22/33) of samples and central nucleation in 82% (27/33) of muscle biopsies. Active myopathic changes, as defined by presence of inflammation or muscle fiber necrosis and regeneration, were seen in 55% (18/33) of samples. Inflammatory infiltrates, ranging from mild to severe, were observed in 33% (11/33). A total of 21% (7/33) of biopsies had evidence of muscle fiber necrosis and regeneration but did not have inflammatory infiltrates." These results can't be found in deposited data. Can't reproduce.
-Some analysis methods or tools were not explicitly stated in the paper and I did not find them in deposited data such as version of DESeq2 for DE or filtering method for PCA, top genes selection for PCA, and I had to decide for myself 
-What specific design did they include in DE was not stated anywhere and I had to decide to include batch



## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

-Batch : yes was able to partially adjust for it
-Gender (females predominant among controls): No couldn't find it in deposited data for controls (imputation is possible in future analyses)
-AGe(younger controls): No couldn't find it in deposted data for controls
-Muscle biopsied (1 for controls and several for cases): No couldn't find it in deposited data
-Site and needle type (2 sites for cases and 1 for controls): No couldn't find it in deposited data
-Parental relationship between samples :No couldn't find it in deposited data


Then take one conclusion of the paper and say how far your analysis supports it.

"STIR+ MRI measures might have substantial predictive value for identifying muscles with DUX4 expression and active disease." 
From [my score correlations](../results/step4_comparison/score_correlations.csv)
with stir (r= 0.606)
with active (r=0.686)
Spearman correlations support the finding but limited by the selection bias discussed below.


## What I would ask the authors

Three questions at most.

 First question:
 I copied this paragraph from methods section: "MRI visible fiducials (gel stickers—SCH, vitamin E capsules—Rochester) were placed on the skin for the major muscles of interest (medial gastrocnemius, tibialis anterior, vastus lateralis, rectus femoris) to localize biopsy coordinates.T2-STIR hyperintense muscles were preferentially biopsied when possible."  => I believe that this is a clear source of selection bias in your paper at the biopsy level (not mentioning other clear sources of selection/information biases such as taking patients from 2 sites and controls from one site, taking different muscle type for each group wihout depositing data about it, absence of randomization techniques at different levels, bias introduced from the fact that one person is interpreting and classifying all images and results which is an important source of heterogeneity and subjectivity) that would yield positive correlations from selecting muscles with active disease processes rather than a representative or random samples of FSHD patients/muscles. How would you defend or explain all these choices?

 After taking the discussion with Tanguy and Pierre Emmanuel into account, and reflecting again on this issue, I change my question 1 to the authors to the following: 
 If we consider your study objectives and the feasibility of a rare disease transcriptomic research, your choices of participants and biopsies selection would be justifiable. However, small changes in the implementation of objective and precisely defined inclusion/exclusion criteria for cases and controls would give more balanced and reproducible groups/results. In future rare disease studies, beside eligibility criteria, what methodological decisions would you add to your research to make your results more reproducible and valid? Would it be any randomization at any particular step, or blinding, or maybe double imaging reaadings or interpretation? 

 Second question: 
 Why did you perform a hierarchical clustering of your samples ? What was the purpose ? I believe that comparing a random sample of controls to a random sample of FSHD patients without classifying on the outcome (DUX4 genes expression) will yield more unbiased results. You took the outcome which is basically the DE of DUX4 genes to classify your samples and then search for a relationship or difference between your groups based on this outcome. This technique will certainly give significant results. 

 Third question:
 we understand that you chose your controls from unaffected but at risk people with a mean age lower than cases (35 vs 54) . However no variable of 'inclusion' was deposited in GEO for controls. Why did you decide to hide important variables related to controls that would defend your choice and make comparisons more plausible ?

I would formulate my questions in a less judgmental tone if I were to send them to the authors because I am aware that it is difficult in real world studies to recruit patients and controls in a random balanced way (particularly in rare diseases and interventional studies) and it is also difficult to conduct assessments and analyses in a complete blinded and objective way with several observers and inter-observer variability check, but I would ask the authors to add their limitations clearly to the discussion section highlighting the descriptive cross-sectional design of their study that generates hypotheses and never test hypotheses. 

## Choices I made and would defend

- Include batch in the design particularly that differences exist between cases and controls.
- Remove 32-0016 from DE. I was hesitant which outlier to keep or remove because I didn't have access to many confounding variables. I am also unable to perform on Python specific sensitivity analyses to decide objectively. I finally decided to remove 32-0016 because it has some particular aspects that are totally opposite to other G1 samples (but here again I wouldn't rely on the hierarchical groups). Most probably that some hidden technical variables make of 32-0016 an outlier.
- Default filter and top 2000 feature selection for PCA and not for DE. In the paper, the authors didn't mention how PCA was performed on data. They probably used a different strategy than mine but at the end the overall result was basically very similar. The percentage of variance explained was higher in my results and I made sure that the filter I used kept the 4 important genes. It did remove some of the 54 DUX4 genes and that is why I didn't keep the filter for the DE. My choice was really based on the purpose of each analysis (PCA vizualize data and try to detect some patterns whereas DE is to have a more comprehensive view of the differences between samples)
-I made choices related to what to consider confounding bias (age, gender, muscle type, site, CSS, etc.), selection bias (absence of randomization, absence of objective and deposited data regarding inclusion/exclusion criteria for cases and controls, relying on MRI/STIR to select specific biopsies, unbalanced selection between cases and controls for the site, number, unclarified "unaffected at risk controls from spouses or parents", etc), information bias (one investigator per assessment without objective criteria for assessment)
- My biggest limitation in this exercise would definitely be my inability to perform trancriptomics advanced analyses or explorations on the data in Python code in the deadlines that we had... although I really tried to.
- Another decision that I was reluctant about is how to direct my choices and analysis: should I be just trying to reproduce the results of the paper regardless of the true value or bias behind it; or should I reanalyze the deposited data with my own choices, with a critical thinking oriented towards the objectives of the study regardless of the authors strategy. For example, If the hierarchical clustering was to be kept in my reproduction of their results, I would just use it for descriptive purposes and I wouldn't use it to search for correlations or significant differences. It was hard to decide on that; and here maybe comes the added value of sensitivity analyses as well; but what I tried to do is to implement small changes in the overall analysis while respecting the overall authors strategy. If I had different objectives (reuse the data and not reproduce the results), I would have made other choices. 


I still have to fill out the paper claims sheet and my results for each gene comparison!!! 


