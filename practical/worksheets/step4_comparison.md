# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: 
- The score is calculated with the log2 difference of each genes relative to the control group average (using DESeq2). The 4 groups represent the lowest to the highest expression from 1 to 4.
"The FSHD score is evaluated by taking the sum of the four biomarkers' log2 difference from the control average."

What you could not apply as stated, and the substitute you chose: 
- PyDESeq2 does not provide the rlog transformation used in the original DESeq2 workflow. To make sure that we take the difference of the library size in the calcul, I choosed to use log2 transformtion of the normalized counts --> log2(normalized counts + 1). (The article do not provide any alternative)

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10 / 5 / 13 / 6| 10 / 5 / 13 / 6 | Yes with the text |
| My score against the deposited score (Spearman) | | 0,995 | Very strong rank correlation |
| Biomarker expression in the controls | very low close to none | very low close to none | Yes |
| STIR-positive biopsies that express DUX4 targets | 20/23 | 20/23 | Yes |
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 and 7.7 | | |
| Score against STIR rating (Spearman) | 0,61 | 0,573 | close |
| Score against pathology score (Spearman) | 0,63  | 0,574 (n=32)| close |

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number. 
- The paper reports 12 correlations with associated p-values. The multiple correction is not mentionned.

## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.
- The paper compares FSHD muscle biopsies with control muscle biopsies, including separate comparisons of the four FSHD expression groups against controls. I followed the same track
- They tried to identify genes associations. I tried to reproduce their experience
- They used RNA sequencing, DESeq2,GOseq and R 3.4. I only used VSCode and their GEO serie
- They didn't explained their treshold and i used 10 counts or more in 9 samples or more
- We used the same genes : TRIM43-LEUTX-PRAMEF2-KHDC1L
- The paper also analyses an extended set of 54 DUX4 candidate genes. I didn't

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 43 ( 34FSHD and 9 Controls) | 43 ( 34FSHD and 9 Controls) | yes |
| Filtering | Not detailled | Filter in the pipeline (equal or more than 10counts in 9samples)| not identical |
| DE method and version | DESeq2, R3.4 and Bioconductor 3.5| log2(normalized counts + 1) | correlation of 0.995 |
| Design and covariates | Group vs controls, exact formula not mentionned | Group vs controls | not totally |
| DUX4 target genes that differ in group 3 | 47/54 | All four tested biomarkers are significative | Yes for the 4, not done for the rest |
| DUX4 target genes that differ in group 4 | 54/54 | All four tested biomarkers are significative | |
| Other genes the paper highlights, and their direction | MYF5, MYOD and muscle structural genes decreased - immune, inflammatory and extracellular matrix genes increased | | |

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data; In Result part we have 8 samples in group 1 but in the article they mentionned 10 samples
- not stated anywhere, decided by me (say what you chose); The exact differential expression design formula, covariates and all filtering thresholds are not fully described in the article so I used th formula in python and choosed my treshold as shown in the [filter](../worksheets/step2_qc.md) part - I performed separate comparisons of each FSHD group against controls
- stated and matching, but I could not apply it (say why). I used log2(normalized counts + 1) instead of the original rlog transformation because it isn't available on python - I used python isntead of R because it is the point of this course - I compared the 4 principal biomarkers and not the 54 DUX4 genes because it was the rule 

## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

- 1. Muscle biopsy - they should use the same muscle
- 2. Mean Age - it influence the muscle composition - 54yo for FSHD and 35yo for controls
- 3. Sex - Not detailled in the data but in the paper we know that the control group is composed of 67% of female. Or it is 34% for the FSHD - selection Bias

Then take one conclusion of the paper and say how far your analysis supports it.

- The paper say that DUX4-target gene expression is associated with active muscle disease and that STIR-positive MRI measurements can help identify muscles with increased DUX4 activity.

My analysis: 

First, the four biomarkers show very low expression in controls and progressively higher expression across FSHD groups 1 to 4. 

Second, 20/23 STIR-positive biopsies express DUX4 target genes in both the paper and my comparison. 

Third, my biomarker score is close to the paper score with STIR rating (0.573) and pathology score (0.574)

Finally, my score of 0.995 shows that my alternative calculation preserves the original sample ranking and correlates with the deposited score.

However, these results do not prove that STIR positivity causes DUX4 expression, it only show association. Furthermore, differences in muscle type, age, sex and biopsy selection could influence the observed expression differences (in my analysis and in the paper).

Therefore, my analysis supports the main biological conclusion of the paper, but it does not constitute a complete reproduction of all its differential expression and pathway analyses.

My analysis supports this conclusion in some way, but it does not constitute a complete reproduction


## What I would ask the authors
 
Three questions at most.
- Could you provide in your code all the informations missing from the control group ? Why didn't u put these 
- Could you clarify all the groups made, maybe with other name or something to help the reader get the information faster ?
- Could you provide your filtering criteria, formula (DESeq2), covariates and adjusted p-value thresholds

## Choices I made and would defend

- I used AI to understand some question but mainly to make sure i was following the good path as a begginer in codding. "Which step should i do now to strictly follow the rules"
- I used log2(normalized counts + 1)
- I calculated the biomarker score relative to the control average, following the biological principle described in the paper
- My main objective was to follow all the step needed to get as close as possible to the result. I tried to understand each step and do the maximum by my self.

Bonus = Biolink and Translator in gitignore doc