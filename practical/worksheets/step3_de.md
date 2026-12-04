# Step 3: differential expression with PyDESeq2

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Design

Input matrix (which file, which filter): data/processed/counts_filtered.csv with the filter : >=10 counts in >=5 samples

Design formula: ~condition

Covariates included and why, or why not: I decided not to include batch effect for a few reasons,

First, in results/step2_qc/pca_by_batch.png, you see that the PCA does not separate samples by batch, therefore there is no significant effect of batch on samples. 
Also, when looking at results/step1_audit/crosstab_batch.csv, you can see that no controls were processed in batch I and II : only controls. If I decided to keep the batch effect, then there would be no way of separating batch effect from condition by only looking at batch I and II. Since I've run the code with the batch effect, I know that it still separate batch and condition effect by comparing with other batch, but it's too risky and not reliable enough. 
Last, I did a sensitivity check : with batch in the design, 3602 genes are significant for FSHD vs control instead of 6763 without batch. 3553 of them are also found without batch. I hypothesize that the genes found in the two design are the most robust ones

Covariates you wanted and could not include, and why: 

I would have wanted to include age and sex, which are not available for the 9 results, tissue and location of sampling, but they aren't available on GEO.

Number of samples per group: Control=9, G1=10, G2=5, G3=13, G4=6

## Results

| Comparison | Genes tested | padj < 0.05 | of which up | of which down |
|------------|--------------|-------------|-------------|---------------|
| FSHD vs Control |20455|6763|4878|1885|
| Group 1 vs Control |20455|3166|2797|369|
| Group 2 vs Control |20455|370|335|35|
| Group 3 vs Control |20455|3877|3019|858|
| Group 4 vs Control |20455|9952|5551|4401|

Figures: MA plot, volcano plot, p-value histogram (in `results/step3_de/`).

Top 10 genes by adjusted p-value for one comparison of your choice, with log2
fold change:

Top 10 genes by adjusted p-value for G4 vs control :

ENSG00000133101.9,CCNA1,98.031,8.7976,0.74578,11.797,4.0644e-32,8.2996e-28
ENSG00000198336.9,MYL4,342.49,7.0887,0.65475,10.827,2.5746e-27,2.6286e-23
ENSG00000180532.10,ZSCAN4,34.736,7.7578,0.7692,10.085,6.4057e-24,4.3601e-20
ENSG00000232423.5,PRAMEF6,73.051,10.328,1.0329,9.9989,1.5404e-23,7.8638e-20
ENSG00000256980.4,KHDC1L,39.115,8.9401,0.90603,9.8674,5.7629e-23,2.3535e-19
ENSG00000011426.10,ANLN,41.599,4.8069,0.49111,9.7878,1.2697e-22,4.3214e-19
ENSG00000280267.3,PRAMEF26,74.914,10.757,1.1169,9.6312,5.9038e-22,1.5158e-18
ENSG00000229571.6,PRAMEF25,74.857,10.756,1.1168,9.6306,5.9385e-22,1.5158e-18
ENSG00000142973.12,CYP4B1,257.07,-3.7671,0.39576,-9.5186,1.7554e-21,3.9827e-18
ENSG00000182580.2,EPHB3,76.336,3.5669,0.37986,9.3901,5.9941e-21,1.224e-17

## Checks

- Describe the p-value histogram: a flat part with a spike near 0, or another shape?

For FSHD vs control, G1 vs control, G3 vs control and G4 vs control, we have a huge spike near 0 and then a flat part. The histogram for G2 vs control has the same shape but the flat part is much higher than for the others histograms, meaning that for this comparison, there is a hug amount of genes which are less differentiated between the two conditions. Furthermore, Only ~1600 genes are the most differentially expressed whereas there are few thousands for other comparisons. 

- Run the analysis with and without batch in the design. Report how many genes
  are significant in both, and in one only.

FSHD_vs_Control: no batch 6763, batch 3602, both 3553, no batch only 3210, batch only 49
G1_vs_Control: no batch 3166, batch 771, both 757, no batch only 2409, batch only 14
G2_vs_Control: no batch 370, batch 207, both 179, no batch only 191, batch only 28
G3_vs_Control: no batch 3877, batch 1899, both 1870, no batch only 2007, batch only 29
G4_vs_Control: no batch 9952, batch 6242, both 6051, no batch only 3901, batch only 191

Without batch : commit bdf6eb2.
With batch : commit 331d8c0.

I directly ran the following code in the terminal, I did 2 commits on github (results with and without including batch effect) and I used the results from these commits to calculate genes common in the two designs : 

uv run python - <<'EOF'
import io, subprocess
import pandas as pd

def sig(commit, comp):
    csv = subprocess.run(["git", "show", f"{commit}:./results/step3_de/de_{comp}.csv"],
                         capture_output=True, text=True, check=True).stdout
    res = pd.read_csv(io.StringIO(csv), index_col=0)
    return set(res.index[res["padj"] < 0.05])

for comp in ["FSHD_vs_Control", "G1_vs_Control", "G2_vs_Control", "G3_vs_Control", "G4_vs_Control"]:
    a, b = sig("bdf6eb2", comp), sig("331d8c0", comp)
    print(f"{comp}: no batch {len(a)}, batch {len(b)}, both {len(a & b)}, "
          f"no batch only {len(a - b)}, batch only {len(b - a)}")
EOF

- Group 1 biopsies show almost no expression of the biomarkers. Count the genes
  that differ between group 1 and the controls, and list the explanations you can
  think of other than the disease.

3166 genes differ between group 1 and the control. 

Here are the lines in 'results/de_G1_vs_control.csv' for the four biomarkers :
ENSG00000144015.4,TRIM43,43.13,0.78252,1.1901,0.65755,0.51083,0.6792
ENSG00000213921.6,LEUTX,15.539,-0.26613,1.4906,-0.17854,0.8583,0.92022
ENSG00000120952.4,PRAMEF2,29.386,0.63155,1.4925,0.42315,0.67219,0.79989
ENSG00000256980.4,KHDC1L,39.115,-0.053014,1.1665,-0.045449,0.96375,0.98193

In fact, adjusted p-values are way above 0.05, therefore they are not higly espressed in group 1 compared to controls. 

Other genes are differentialy expressed, that means that other covariates can be responsible appart from the condition like the tissue sample, batch, age, sex... This could be linked also to samples 01-0037 and 32-0016 which are both in the batch I. We know from the article that these samples were enriched in genes associated with extracellular matrix, inflammatory response, immune response and development and differentiation when compared to the control samples. Most of the genes differentialy expressed between group1 and controls could be these genes. 

## Decisions I made

-On line 34, I've decided not to change "ADJUST_FOR_BATCH = False", therefore only keeping the effect of condition and not the batch effect.

