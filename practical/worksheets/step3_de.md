# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): Counts_filtered.csv ; default rule with treshhold of 10 (I didn't know how to write the code to add my outlier exclusion to this file so the script was run on the 43 samples)
Design formula:  ~ batch + condition; ~ batch + group
Covariates included and why, or why not: I adjusted for Batch because there was a batch effect detected on PCA exploration that was recoverable;
Covariates you wanted and could not include, and why: I wanted to include Gender and age which were missing for the controls although differences were reported by the authors. I wanted also to include or at least test for differences in site (rochester vs seattle) but I couldn't find this variable in the dataset. I wanted to include a term for parental dependency between samples but data were not available; Same for muscle type which was missing. I think these variables could be important confounders in the comparison between FSHD and controls.
Number of samples per group: Control=9, G1=10, G2=5, G3=13, G4=6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |19258     |3546          |2832         |714 |
| Group 1 vs Control | 19258|792            |742          |50 |
| Group 2 vs Control |19258 |234            |217           | 17|
| Group 3 vs Control |19258 |1880           |1503         |377 |
| Group 4 vs Control | 19258| 6100           |3651          |2449 |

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
ENSG00000204505.4, PRAMEF9,  23.347, 1.6157e-67
ENSG00000274764.5,PRAMEF27, 23.093, 3.7625e-65
ENSG00000182330.10,PRAMEF8, 22.286, 2.9428e-44
ENSG00000204510.5,PRAMEF7, 21.699, 8.0015e-37
ENSG00000105664.10,COMP, 7.6983, 2.9749e-12
ENSG00000124762.13,CDKN1A, 3.2735, 1.0094e-09
ENSG00000188257.10,PLA2G2A, 5.9689, 4.2001e-08
ENSG00000116690.12,PRG4, 4.668, 4.6307e-08
ENSG00000041982.15,TNC, 3.3529, 6.3419e-08
ENSG00000000005.5,TNMD, 5.1142, 8.9083e-08

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

a flat part with a spike near 0

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.
 
  Without Batch, 
  FSHD vs Controls, 6558 sig genes
  G1 vs controls, 3158 sig genes
  G2 vs controls, 383 sig genes
  G3 vs controls, 3804 sig genes
  G4 vs controls, 9614 sig genes
  There are around 3000 more significant genes in the without batch design vs the batch design

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

  There are 792 significantly different genes between G1 and controls.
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
-Compare all FSHD to controls regardless of rank
