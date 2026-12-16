# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): counts_no_outliers.csv; outlier 32-0016 removed; no filter appliied.
Design formula:  ~ batch + condition; ~ batch + group
Covariates included and why, or why not: I adjusted for Batch because there was a batch effect detected on PCA exploration that could be partially recoverable;
Covariates you wanted and could not include, and why: I wanted to include Gender and age which were missing for the controls although differences were reported by the authors. I wanted also to include or at least test for differences in site (rochester vs seattle) but I couldn't find this variable in the dataset. I wanted to include a term for parental dependency between samples but data were not available; Same for muscle type which was missing. I think these variables could be important confounders in the comparison between FSHD and controls.
Number of samples per group: Control=9, G1=9, G2=5, G3=13, G4=6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |27506    |2809          |2264         |545 |
| Group 1 vs Control |27506 |97            |73           |24 |
| Group 2 vs Control |27506 |292           |261           | 31|
| Group 3 vs Control |27506 |2715          |2026         |689 |
| Group 4 vs Control |27506 |6795          |4078          |2717 |

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).
MA plots:
![FSHD_vs_controls](../results/step3_de/ma_FSHD_vs_Control.png) 
![G1_vs_control](../results/step3_de/ma_G1_vs_Control.png)
![G2_vs_control](../results/step3_de/ma_G2_vs_Control.png) 
![G3_vs_control](../results/step3_de/ma_G3_vs_Control.png) 
![G4_vs_control](../results/step3_de/ma_G4_vs_Control.png)
p-value histogram:
![FSHD_vs_controls](../results/step3_de/pvalue_histogram_FSHD_vs_Control.png) 
![G1_vs_control](../results/step3_de/pvalue_histogram_G1_vs_Control.png) 
![G2_vs_control](../results/step3_de/pvalue_histogram_G2_vs_Control.png) 
![G3_vs_control](../results/step3_de/pvalue_histogram_G3_vs_Control.png) 
![G4_vs_control](../results/step3_de/pvalue_histogram_G4_vs_Control.png)
Volcano plot: 
![FSHD_vs_controls](../results/step3_de/volcano_FSHD_vs_Control.png) 
![G1_vs_control](../results/step3_de/volcano_G1_vs_Control.png) 
![G2_vs_control](../results/step3_de/volcano_G2_vs_Control.png) 
![G3_vs_control](../results/step3_de/volcano_G3_vs_Control.png) 
![G4_vs_control](../results/step3_de/volcano_G4_vs_Control.png)

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

FSHD vs controls comparison: 
Ensemble , gene_name, log2FoldChange, padj
-------------------------------------------
ENSG00000204505.4,PRAMEF9,23.578,7.2814e-71
ENSG00000274764.5,PRAMEF27,23.153,2.8238e-67
ENSG00000182330.10,PRAMEF8,22.374,6.2035e-46
ENSG00000204510.5,PRAMEF7,22.003,5.2602e-39
ENSG00000124762.13,CDKN1A,3.291,1.4538e-09
ENSG00000105664.10,COMP,5.8881,1.6952e-08
ENSG00000187908.15,DMBT1,7.864,4.6187e-08
ENSG00000082397.16,EPB41L3,1.5304,4.5072e-07
ENSG00000116690.12,PRG4,3.9691,4.5072e-07
ENSG00000204501.6,PRAMEF15,7.2913,7.3198e-07

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

a flat part with a spike near 0

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
 
  Without Batch, 
[FSHD_vs_Control] genes tested: 27506  padj < 0.05: 6461  up: 4718  down: 1743
[G1_vs_Control] genes tested: 27506  padj < 0.05: 690  up: 630  down: 60
[G2_vs_Control] genes tested: 27506  padj < 0.05: 466  up: 426  down: 40
[G3_vs_Control] genes tested: 27506  padj < 0.05: 4581  up: 3417  down: 1164
[G4_vs_Control] genes tested: 27506  padj < 0.05: 10552  up: 5967  down: 4585

Without batch, there were 3652 more sig genes in FSHD vs Controls; 593 more sig genes in G1 vs Controls; 174 more sig genes in G2 vs Controls; 1866 more sig genes in G3 vs Controls; and 3757 more sig genes in G4 vs COntrols. 

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

  There are 97 significantly different genes between G1 and controls.
  G1 are significantly older than controls, and age can affect gene expression in muscle biospsies.
  G1 are predominantly males whereas controls are predominantly females, and gender can affect gene expression in muscle biopsies.
  The muscle type can also affect the difference in genes expression.
  I would also think of other factors related to lifestyle and other habits :
  Physical activity for example especially if any high intensity exercise was performed before biopsy (to note that FSHD affects the capacity of the patient to exercise, so some details are necessary to assess the relationship and potential confounding)
  Alcohol and smoking can affect gene expression in muscle biopsies
  Food and water intake as well
  Stress and sleep quality
  We can also think of the socioeconomic or socioprofessional status of the participant which indirectly affcet gene expression in muscle biopsies 


## Decisions I made

-Keep batch as covariate
-Run the DE on the total gene counts no filter added and with the exclusion of 32-0016

