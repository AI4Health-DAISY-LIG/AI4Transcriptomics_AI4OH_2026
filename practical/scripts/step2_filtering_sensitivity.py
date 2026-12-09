"""Compare gene-filtering thresholds and assess biomarker retention."""

import pandas as pd

import config
from step2_qc_exploration import load_counts

OUT = config.RESULTS / "step2_qc"
OUT.mkdir(parents=True, exist_ok=True)

# Load counts and correctly aligned sample metadata.
counts, meta = load_counts()

# Verify complete sample matching.
assert not meta["condition"].isna().any()
assert meta.index.equals(counts.columns)

# Load the GENCODE annotation.
annotation = pd.read_csv(config.GENE_NAMES)

# Remove version suffixes from count matrix identifiers.
count_ids = counts.index.astype(str).str.replace(
    r"\.\d+$", "", regex=True
)

# Use the smallest condition group as the sample threshold.
min_samples = int(meta["condition"].value_counts().min())

# Compare three minimum-count thresholds.
thresholds = [5, 10, 20]

summary = []
biomarker_results = []

print("Samples:", counts.shape[1])
print("Genes before filtering:", counts.shape[0])
print("Minimum samples:", min_samples)

for min_count in thresholds:

    keep = (counts >= min_count).sum(axis=1) >= min_samples

    n_retained = int(keep.sum())

    summary.append({
        "min_count": min_count,
        "min_samples": min_samples,
        "genes_before": len(counts),
        "genes_retained": n_retained,
        "genes_removed": len(counts) - n_retained,
        "percentage_retained": round(
            100 * n_retained / len(counts), 2
        ),
    })

    for gene in config.BIOMARKERS:

        gene_ids = annotation.loc[
            annotation["gene_name"] == gene,
            "gene_id_noversion"
        ]

        matched_ids = counts.index[count_ids.isin(gene_ids)]

        retained_ids = [
            gene_id for gene_id in matched_ids
            if keep.loc[gene_id]
        ]

        if len(matched_ids) == 0:
            status = "NOT FOUND"
        elif len(retained_ids) == len(matched_ids):
            status = "RETAINED"
        elif len(retained_ids) == 0:
            status = "FILTERED OUT"
        else:
            status = "PARTIALLY RETAINED"

        biomarker_results.append({
            "min_count": min_count,
            "min_samples": min_samples,
            "gene_name": gene,
            "matched_gene_ids": "; ".join(matched_ids),
            "retained_gene_ids": "; ".join(retained_ids),
            "status": status,
        })

# Save reproducible results.
summary_df = pd.DataFrame(summary)
biomarker_df = pd.DataFrame(biomarker_results)

summary_df.to_csv(
    OUT / "filtering_sensitivity.csv", index=False
)

biomarker_df.to_csv(
    OUT / "biomarker_retention.csv", index=False
)

print("\nGENE FILTERING SENSITIVITY")
print(summary_df.to_string(index=False))

print("\nBIOMARKER RETENTION")
print(biomarker_df.to_string(index=False))

print("\nResults saved to:", OUT)