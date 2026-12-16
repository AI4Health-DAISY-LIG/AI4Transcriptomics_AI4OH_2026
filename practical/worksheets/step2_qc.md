# Step 2: quality control and exploration

*Worksheet. Fill it as you work and commit it with your code. Your report on UNESS cites it as evidence.*

## Filtering

| Filter      | Threshold I chose             |       Why            | Samples and genes before 
|-------------|-------------------------------|----------------------|-------------------------
| Gene counts | >= 10 counts in >= 9 samples | Remove low-count genes | 43 samples; 27,506 genes  

|           after          |
 --------------------------
| 43 samples; 19,258 genes |

Does the paper state its thresholds? Quote them if it does, say so if it does not.
Do the four biomarker genes of the paper pass your filter? 

The paper's Methods do not specify a numerical threshold
All four biomarkers pass the filter

## Exploration

Figures (in `results/step2_qc/`):

- PCA coloured by condition: .../pca_by_condition.png
- PCA coloured by each technical variable:
  Batch : .../pca_by_batch.png
  Instrument : .../pca_by_instrument_model.png
  Tissu : . .../pca_by_tissue.png
- PCA coloured by the authors' group (`rnaseq.rank`): 

Name the variable that separates the samples on PC1, then on PC2: the condition,
a technical variable, the authors' group, or none you can name. Give the variance
PC1 and PC2 explain.

PC1 explains approximately 64% of the variance and partly separates controls from FSHD samples
PC2 explains approximately 11% of the variance. Group 4 has higher values, while two group 1 samples (01-0037 and 32-0016) are isolated at the bottom


Compare your PCA with Figure 3 of the paper. The same or not, and why:
Our PCA shows a similar overall pattern to Figure 3, although PC1 and PC2 explain approximately 64% and 11% of the variance, compared with 38% and 14% in the paper

This may reflect difference in preprocessing. 

## Samples I excluded, and why

I did not exclude any samples. I think isolated position is not sufficient to justify exclusion.  

## Decisions I made

I retained all 43 samples by matching them using title. I tested n_top = 1000 and obtained a similar PCA pattern, so I kept n_top = 2000 for the main analysis
The 1000 gene analysis is here : .../results/step2_qc_1000genes/pca_by_condition.png

