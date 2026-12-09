# Step 4: comparison with the paper

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## The biomarker score

How the paper computes the score, in your words, with the sentence you rely on: To undertsand this, Materials and Methods section was studied more thoroughly again. The 4 potential biomarkers were already identified in the previous studies:"The FSHD clustering and score of the RNA-Seq samples were based upon four FSHD-positive biomarkers that were previously found in Yao, 2014 [18, 28]: LEUTX, KHDC1L, PRAMEF2 and TRIM43. " The main sentence I was relying on to understand the calculation is: "The FSHD score is evaluated by taking the sum of the four
biomarkers’ log2 difference from the control average." So, after applying the log2 to the expression data with DESeq2, the scientists calculated the differences between the expression of each of these 4 genes in the sample and its average expression in controls, and summed up the 4 obtained differences which was the score.

What you could not apply as stated, and the substitute you chose: The rlog transformation was not available in PyDESeq2 workflow, as it was stated. The log2(CPM + 1) was chosen as an approximation. I normalized raw counts to counts per million (CPM), applied the log2 transformation, subtracted the mean expression of each gene in controls, and summed the four differences. This approximates the authors' score but does not reproduce rlog exactly.
According to some articles (like https://www.zubairkhalid.com/knowledge/bioinformatics/deseq2-error-troubleshooting ): "For visualization transformations, vst() handles zeros gracefully and has largely replaced rlog() for large datasets, so switching from rlog() to vst() resolves the same underlying issue without changing the size factor type." However, eventually log2(CPM + 1) was applied.

| Item | Paper or GEO | Me | Agree? |
|------|--------------|-----|--------|
| Biopsies in groups 1, 2, 3 and 4 | 10, 5, 13, 6| 10, 5, 13, 6| yes|
| My score against the deposited score (Spearman) |-| (r_s=0.991, n=34)|yes |
| Biomarker expression in the controls | Most biomarkers had zero or very low expression|My combined score in controls: min = −0.01, median = −0.01, max = 0.06 | not much|
| STIR-positive biopsies that express DUX4 targets | 20/23 (87%); 21/23 (91%) excluding one atypical sample| Not calculated in my analysis| cannot be compared|
| Mean score in MRI-normal and in STIR-positive muscles | 1.4 (SD 2.4) and 7.7 (SD 5.7), respectively|not calculated |cannot be compared |
| Score against STIR rating (Spearman) | r_s = 0.61,p < 0.001| r_s = 0.603, n = 34| similar|
| Score against pathology score (Spearman) |r_s = 0.63, p < 0.001 | r_s = 0.585,\ n = 32| almost similar|

The paper gives several of its correlations a p-value. Count the correlations it
reports, and say whether the authors corrected for that number.
I counted 12 correlations with reported p-values in the main text. I did not find a statement indicating that the authors corrected these correlation tests for multiple comparisons.
## Differential expression

Summarise what the paper reports: which comparisons, which method and software
versions, which thresholds, which genes. Then the same items from your own
`results/`.

| Item | Paper | Me | Agree? |
|------|-------|-----|--------|
| Samples used | 34 FSHD biopsies and 9 controls| 34 FSHD and 9 controls; 43 samples total| yes|
| Filtering | filtering unqualified reads, followed by trimming Illumina universal adapter
using Trimmomatic-0.32. The preprocessed reads
were aligned to genome build hg38 using Tophat-21.0/Bowtie2-
2.2.6. To profile the gene expression, the gene features and
annotation were first obtained from GENCODE v24|Minimum 10 counts in at least 9 samples; 19,258 genes were retained | no - different filtering|
| DE method and version |DESeq2; R 3.4 and Bioconductor 3.5 | PyDESeq2| almost - similar method as one substitues another|
| Design and covariates |The authors compared FSHD samples with controls and classified FSHD samples into four groups based on the expression of four DUX4 biomarkers. Differential expression was analysed using DESeq2|in step 3: two designs with and without batch | cannot be ssessed identically - it can be used as a supplementary tool |
| DUX4 target genes that differ in group 3 | 47 of the 54 DUX4 candidate genes were differentially expressed in group 3 vs controls| LEUTX, KHDC1L, PRAMEF2, TRIM43 were all significant (padj < 0.05)| yes, but for the 4 genes that were selected|
| DUX4 target genes that differ in group 4 |All 54 of the 54 DUX4-induced candidate genes were differentially expressed in group 4 vs controls | LEUTX, KHDC1L, PRAMEF2, TRIM43 were all significant (padj < 0.05)| yes, but for the 4 genes that were selected|
| Other genes the paper highlights, and their direction |In the group 1 outlier samples, Myf5, MyoD and many muscle structural/differentiation genes were decreased, while genes associated with the extracellular matrix, immune response and inflammation were increased. Complement-pathway genes were also elevated in some group 1 and group 2 samples| Did not compare precisely these genes but other significant genes were identified in the analysis| not assessed|

## What is missing to reproduce the paper

List each missing element and classify it:

- stated in the paper but not matching the deposited data:
Gene counting - The authors used GENCODE v24 and summarizeOverlaps with IntersectionStrict.
RNA seq preprocessing - The authors used Trimmomatic for read preprocessing and TopHat/Bowtie2 for alignment. I started from the deposited gene-count matrix, so I could not reproduce these steps from the raw sequencing reads in my pipeline.
- not stated anywhere, decided by me (say what you chose):
Gene filtering - min 10 counts in at least 9 samples, resulting in 19,258 genes. This was filtering choice present in the code.
FSHD score calculation - The authors calculated the score using DESeq2 regularized log-transformed expression (rlog). I used log2(CPM + 1) as an approximation. 
- stated and matching, but I could not apply it (say why).
Full DUX4 target-gene comparison - The paper reports that 47 of 54 candidate DUX4 target genes were differentially expressed in group 3 and all 54 in group 4. I checked four biomarkers (LEUTX, KHDC1L, PRAMEF2 and TRIM43).
## What the design allows the paper to claim

The paper compares FSHD biopsies with control biopsies. List the differences
between the two sets of biopsies other than the disease, and say for each one
whether you could adjust for it with the deposited data.

Age: FSHD participants were older on average. No, control ages as their values were 0 in metadata.
Sex:sex distributions differed between groups. No, control sex data was their values were 0 in metadata.
Sample size:34 FSHD samples and 9 controls. Cannot be adjusted for; the limited control group is decreasing the statistical significance.
Muscle type: controls were quadriceps; FSHD biopsies came from several muscles. Metadata available, but I did not adjust for it. All controls were quadriceps, limiting adjustment.
Sequencing batch:groups were unevenly distributed across batches. Yes, I included batch, but confounding might be present.

Then take one conclusion of the paper and say how far your analysis supports it.

In conclusion of the study it was summarized that DUX4 target gene expression was detected only in FSHD-affected muscles and not in control
muscles. Hence, FSHD muscles most likely to have active disease and higher levels
of DUX4 target gene expression and might be useful in early phase therapeutic trials to demonstrate target engagement in therapies aiming to suppress DUX4 expression. My analysis supports this result because the biomarker score increased across the authors' groups and demonstarted a very strong correlation with the deposited RNA-seq score (Spearman ρ = 0.991, n = 34). But, I used log2(CPM + 1) instead of rlog, so this is an approximate reproduction and not fully follows the calculations of the scientists.

## What I would ask the authors

- The biological variables such as age and sex was missing for control groups - so how this can be overpass the potential confounding in the reliable analysis?
- Are there any different statistically significant methodological tools for calculation of biomarker score other than presented in the paper?
- Will be there any other studies that will include more sample size? Or there is a possibility of using the statistical simulations to validate the findings instead? 

## Choices I made and would defend

The log2(CPM + 1) was used as a substitute to rlog, because the original transformational method was not available. I filtered genes with at least 10 counts in at least 9 samples and compared models with and without batch adjustment. These choices are considered as limitations which cannot be used for the whole reproduction of the original analysis (but can be used to compare).
