"""Evaluate PCA sensitivity to the number of highly variable genes."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

from sklearn.decomposition import PCA

import config
from step2_qc_exploration import scatter_by

OUT = config.RESULTS / "step2_qc" / "pca_sensitivity"
OUT.mkdir(parents=True, exist_ok=True)

# Load the filtered raw counts and aligned metadata.
counts = pd.read_csv(
    config.PROCESSED / "counts_filtered.csv",
    index_col=0
)

meta = pd.read_csv(
    config.PROCESSED / "metadata.csv",
    index_col=0
)

# Verify sample matching and metadata alignment.
assert counts.columns.is_unique
assert meta.index.is_unique
assert meta.index.equals(counts.columns)
assert not meta["condition"].isna().any()

print("Samples:", counts.shape[1])
print("Filtered genes:", counts.shape[0])

# Apply the same normalization as the main QC script.
library_sizes = counts.sum(axis=0)

if (library_sizes <= 0).any():
    raise ValueError("A sample has zero total counts.")

cpm = counts / library_sizes * 1e6
logcpm = np.log2(cpm + 1)

# Rank genes according to expression variance.
ranked_genes = logcpm.var(axis=1).sort_values(
    ascending=False
).index

# Compare different numbers of variable genes.
n_top_values = [500, 1000, 2000, 5000]

summary = []

for n_top in n_top_values:

    print(f"\nRunning PCA with {n_top} variable genes")

    top = ranked_genes[:n_top]

    x = logcpm.loc[top].T
    x = x - x.mean(axis=0)

    pca = PCA(n_components=10, random_state=42)

    names = [f"PC{i + 1}" for i in range(10)]

    pcs = pd.DataFrame(
        pca.fit_transform(x),
        index=x.index,
        columns=names
    )

    ratio = pca.explained_variance_ratio_

    # Save PCA scores and explained variance.
    pcs.to_csv(OUT / f"pca_scores_{n_top}.csv")

    pd.DataFrame({
        "component": names,
        "variance_explained": ratio
    }).to_csv(
        OUT / f"pca_variance_{n_top}.csv",
        index=False
    )

    # Record explained variance for comparison.
    summary.append({
        "n_top": n_top,
        "PC1_percent": round(ratio[0] * 100, 2),
        "PC2_percent": round(ratio[1] * 100, 2),
        "PC1_PC2_percent": round(
            (ratio[0] + ratio[1]) * 100, 2
        ),
        "first_10_PC_percent": round(
            ratio.sum() * 100, 2
        )
    })

    # Generate PCA plots by condition and batch.
    for var in ["condition", "char:batch"]:

        safe = var.replace("char:", "")

        scatter_by(
            pcs,
            meta[var],
            var,
            ratio,
            f"PCA: top {n_top} variable genes, by {safe}",
            OUT / f"pca_{n_top}_by_{safe}.png"
        )

    print(f"PC1: {ratio[0] * 100:.2f}%")
    print(f"PC2: {ratio[1] * 100:.2f}%")
    print(f"PC1 + PC2: {sum(ratio[:2]) * 100:.2f}%")

# Save the comparison table.
summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "pca_sensitivity_summary.csv",
    index=False
)

print("\nPCA SENSITIVITY SUMMARY")
print(summary_df.to_string(index=False))

print("\nResults saved to:", OUT)