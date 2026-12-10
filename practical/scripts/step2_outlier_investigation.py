"""Investigate potential outliers identified in PCA."""

import numpy as np
import pandas as pd

import config
from step2_qc_exploration import load_counts

OUT = config.RESULTS / "step2_qc"
OUT.mkdir(parents=True, exist_ok=True)

# Load raw counts and aligned metadata.
counts, meta = load_counts()

# Load PCA scores from the selected 2000-gene analysis.
pcs = pd.read_csv(
    OUT / "pca_sensitivity" / "pca_scores_2000.csv",
    index_col=0
)

# Verify sample alignment.
assert counts.columns.is_unique
assert meta.index.is_unique
assert pcs.index.is_unique
assert meta.index.equals(counts.columns)
assert pcs.index.equals(meta.index)
assert not meta["condition"].isna().any()

# Calculate technical quality indicators.
qc = pd.DataFrame(index=counts.columns)

qc["library_size"] = counts.sum(axis=0)
qc["library_size_millions"] = (
    qc["library_size"] / 1e6
).round(2)

qc["detected_genes"] = (counts > 0).sum(axis=0)

qc["genes_with_10_counts"] = (
    counts >= 10
).sum(axis=0)

# Add PCA coordinates.
qc["PC1"] = pcs["PC1"]
qc["PC2"] = pcs["PC2"]

# Calculate distance from the PCA origin.
qc["PCA_distance"] = np.sqrt(
    qc["PC1"] ** 2 + qc["PC2"] ** 2
)

# Add available clinical and technical metadata.
variables = [
    "gsm",
    "condition",
    "char:batch",
    "char:age",
    "char:gender",
    "char:path.score",
    "char:inflam",
    "char:active",
    "char:stir",
    "char:t1",
    "char:fat.fraction",
    "char:rnaseq.score",
    "char:rnaseq.rank",
]

for var in variables:
    if var in meta.columns:
        qc[var] = meta[var]

# Rank samples by distance in PC1-PC2 space.
qc = qc.sort_values(
    "PCA_distance", ascending=False
)

qc.index.name = "sample_id"

# Select five extreme observations for investigation.
candidates = qc.head(5)

# Save results.
qc.to_csv(OUT / "sample_qc_summary.csv")

candidates.to_csv(
    OUT / "potential_outliers.csv"
)

# Print cohort-level QC statistics.
print("TOTAL SAMPLES:", len(qc))

print("\nCOHORT QUALITY CONTROL SUMMARY")

print(
    qc[
        [
            "library_size_millions",
            "detected_genes",
            "genes_with_10_counts"
        ]
    ].describe().round(2).to_string()
)

print("\nFIVE MOST EXTREME PCA OBSERVATIONS")

print(candidates.round(3).to_string())

print("\nTWO MOST EXTREME OBSERVATIONS")

print(candidates.head(2).round(3).to_string())

print("\nResults saved to:", OUT)
print("No samples have been excluded.")