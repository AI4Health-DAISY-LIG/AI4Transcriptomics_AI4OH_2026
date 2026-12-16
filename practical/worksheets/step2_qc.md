# Step 2: quality control and exploration

## Filtering

| Filter | Threshold I chose | Why | Samples and genes before | after |
|--------|-------------------|-----|--------------------------|-------|
| Low expression genes | >= 10 counts in >= 9 samples | rules in "gene_filter.txt" | counts: 27506 genes x 43 samples | genes kept: 19258 / 27506 |

- Does the paper state its thresholds? Quote them if it does, say so if it does not.**In the "Methods" section there is no threshold for filtering the expression genes. We only have read quality filtering, adapter trimming, alignment, and read counting.**

- Do the four biomarker genes of the paper pass your filter? **Yes because (LEUTX, KHDC1L, TRIM43, PRAMEF2) are not expressed in the controls but clearly on 24 FSHD samples as shown on the Fig1. of the article**.
*With the python code we can see the expression :Genes samples with ≥ 10 counts LEUTX	10 KHDC1L	20 PRAMEF2	17 TRIM43	14*

(AI USAGE : I will use AI to get a code lign to confirm what i supposed base on the article:
uv run python -c "import pandas as pd; g=pd.read_csv('data/processed/gene_names.csv'); n=['LEUTX','KHDC1L','PRAMEF2','TRIM43']; print(g.columns.tolist()); print(g[g.apply(lambda r: r.astype(str).isin(n).any(), axis=1)])"
                 gene_id gene_id_noversion gene_name       gene_type
433    ENSG00000120952.4   ENSG00000120952   PRAMEF2  protein_coding
7085   ENSG00000144015.4   ENSG00000144015    TRIM43  protein_coding
19970  ENSG00000256980.4   ENSG00000256980    KHDC1L  protein_coding
52485  ENSG00000213921.6   ENSG00000213921     LEUTX  protein_coding

uv run python -c "import pandas as pd; c=pd.read_csv('data/processed/counts_filtered.csv', index_col=0); c.index=c.index.astype(str).str.split('.').str[0]; ids={'LEUTX':'ENSG00000213921','KHDC1L':'ENSG00000256980','PRAMEF2':'ENSG00000120952','TRIM43':'ENSG00000144015'}; [print(n, i in c.index, (c.loc[i]>=10).sum() if i in c.index else 'filtered out') for n,i in ids.items()]"
LEUTX True 10
KHDC1L True 20
PRAMEF2 True 17
TRIM43 True 14)
 
## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: 
- PCA coloured by each technical variable: 
- PCA coloured by the authors' group (`rnaseq.rank`): 

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

There is no real variable that strictly separates PC1, the [PCA by rank](../results/step2_qc/pca_by_rnaseq_rank.png) seems to display a gradiant from rank 1 to 4 with 2 unlikely samples (whixh are the same in the Fig.3 of the article). With [PCA by Condition](../results/step2_qc/pca_by_condition.png) controls are more on the left and FSHD more on the right toward positive values of PC1 even if they are still mixed together.
The same observation is done for PC2, I will go with the same samples since the rank 4 form a group above all the others. Variance PC1 = 63.86% and PC2 = 11.17% (round up)

Compare your PCA with Figure 3 of the paper. The same or not, and why:
The figure is not strictly the same but there is a lot of similarities :
- 01-0037 & 32-0016 are the same off-centered subject from group 1
- We can distinguish the same dots placed with a similar position on the article fig.3
But we can see that the variance is not the same, there is a distinction between controls group 1 and fshd group 1

## Samples I excluded, and why

- I will keep all the samples, the 2 off-center samples may be wrong but since they have a good size in the library, corresponding with the size of the other sample it seems normal to me

## Decisions I made

- I had to put the 01-0022-1 back in the '..\results\step1_audit\sample_table.csv' because it was generating an error on the step2 script. I changed the join key to "title", which matches all 43 samples (see step 1).
- I decided to keep 10 as a minimum count threshold and the same code because it make sure that we dont miss any of the 4 expressed genes after my check in the files.   
- I decided to keep 2000 as n_top because the overall conclusion doesn't change. The separation between Controls and FSHD looks similar to me. However the percentage of variance explained changes with the number of selected genes (n_top = 5000, PC1 = 65% et PC2 = 9% / n_top = 1000, PC1 = 62% et PC2 = 13%)
- I will keep 01-0037 & 32-0016 for my future analyzes
