"""Step 2: quality control and exploration of the raw counts.

Outputs (results/step2_qc/):
  library_sizes.png                 total counts per sample, coloured by condition
  gene_filter.txt                   genes before and after filtering, with the rule used
  pca_variance.csv                  variance explained by the first 10 components
  pca_scores.csv                    PC1 to PC10 per sample
  pca_by_<variable>.png             PC1 vs PC2 coloured by condition and by each variable
  data/processed/counts_filtered.csv   filtered raw counts (genes x samples), input of step 3
  data/processed/metadata.csv          one row per sample column of the counts, with condition

Decisions marked TODO(student) are yours. Record them in worksheets/step2_qc.md.

Run:  uv run python scripts/step2_qc_exploration.py
"""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step2_qc"
AUDIT = config.RESULTS / "step1_audit"


def load_counts() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Raw counts (genes x samples) and metadata aligned on the sample columns."""
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)
    samples = pd.read_csv(AUDIT / "sample_table.csv")
    # TODO(student): read results/step1_audit/counts_header_check.txt first. This join keeps
    # only the count columns whose name equals a GEO sample_i column has no match,
    # find out which biopsy it is and decide: rename it, or leave it out and say why.d. If a
    
    #Use GEO title because all 43 count column match The sample_id field does not match sample 01-0022-1.no sample needs to be excluded.
    key = "title"
    # Verif que tous les échantillon correspond
    if set(samples[key]) != set(counts.columns):
        raise ValueError("Samples do not match")

    # ordonner les colonnnes de counts comme les ligne de sample
    meta = samples.set_index(key).reindex(counts.columns)
    print(f"Sample matching: {len(meta)} samples")

    return counts, meta


def scatter_by(pcs: pd.DataFrame, values: pd.Series, var: str, ratio, title: str, path) -> None:
    """PC1 against PC2, coloured by one variable (colour scale if numeric with many values)."""
    fig, ax = plt.subplots(figsize=(6, 5))
    numeric = pd.to_numeric(values, errors="coerce")
    if numeric.notna().any() and numeric.nunique() > 8:
        na = numeric.isna()
        ax.scatter(pcs.loc[na, "PC1"], pcs.loc[na, "PC2"], c="lightgrey", s=35, label="no value")
        sc = ax.scatter(pcs.loc[~na, "PC1"], pcs.loc[~na, "PC2"], c=numeric[~na], cmap="viridis", s=35)
        fig.colorbar(sc, ax=ax, label=var.replace("char:", ""))
        if na.any():
            ax.legend(fontsize=7)
    else:
        levels = values.astype(object).where(values.notna(), "no value").astype(str)
        for level in sorted(levels.unique()):
            idx = levels == level
            ax.scatter(pcs.loc[idx, "PC1"], pcs.loc[idx, "PC2"], label=level, s=35, alpha=0.8)
        ax.legend(fontsize=7, title=var.replace("char:", ""))
    ax.set_xlabel(f"PC1 ({ratio[0]:.0%})")
    ax.set_ylabel(f"PC2 ({ratio[1]:.0%})")
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    config.PROCESSED.mkdir(parents=True, exist_ok=True)
    counts, meta = load_counts()
    counts = counts.loc[:, ~meta["condition"].isna()]
    meta = meta.loc[counts.columns]
    print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples")

    # Library sizes, nb total de comptage par biopsy
    lib = counts.sum(axis=0)
    colors = meta["condition"].map({"Control": "tab:blue", "FSHD": "tab:red"})
    fig, ax = plt.subplots(figsize=(12, 4))
    ax.bar(range(len(lib)), lib.values / 1e6, color=colors.values)
    ax.set_xticks(range(len(lib)))
    ax.set_xticklabels(lib.index, rotation=90, fontsize=6)
    ax.set_ylabel("counts (millions)")
    ax.set_title("Library size per sample (blue: control, red: FSHD)")
    fig.tight_layout()
    fig.savefig(OUT / "library_sizes.png", dpi=150)
    plt.close(fig)

    # Gene filtering.
    # TODO(student): choose and justify the rule. The default keeps a gene when at least
    # `min_samples` samples have `min_count` counts or more, with min_samples = smallest group.
    # Check what your rule does to the four biomarker genes of the paper (config.BIOMARKERS).
    min_count = 10
    min_samples = int(meta["condition"].value_counts().min())
    
    # Comparaison different filtering
    # Load gene names
    gene_names = pd.read_csv(config.GENE_NAMES)
    for threshold in [5, 10, 20]:
        keep_test = (counts >= threshold).sum(axis=1) >= min_samples
        print("Threshold:", threshold)
        print("Genes kept:", keep_test.sum())

    # Check the four biomarkers
        for gene in config.BIOMARKERS:
            gene_ids = gene_names[gene_names["gene_name"] == gene]["gene_id"]
        
            for gene_id in gene_ids:
                if gene_id in counts.index:
                    n_samples = (counts.loc[gene_id] >= threshold).sum()

                    if n_samples >= min_samples:
                        print(gene, n_samples, "samples - Kept")
                    else:
                        print(gene, n_samples, "samples - Removed")
    
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    filtered = counts.loc[keep]
    
    (OUT / "gene_filter.txt").write_text(
        f"rule: >= {min_count} counts in >= {min_samples} samples\n"
        f"genes before: {len(counts)}\ngenes after: {len(filtered)}\n",
        encoding="utf-8",
    )
    print(f"genes kept: {len(filtered)} / {len(counts)}")
    filtered.to_csv(config.PROCESSED / "counts_filtered.csv")
    meta.to_csv(config.PROCESSED / "metadata.csv")

    # log2 CPM and PCA on the most variable genes.
    cpm = filtered / filtered.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 1)
    
        # Test PCA with 1000, 2000 and 5000 genes
    for n in [1000, 2000, 5000]:

        top_genes = logcpm.var(axis=1).sort_values(ascending=False).index[:n]
        X = logcpm.loc[top_genes].T

        pca = PCA(n_components=2)
        scores = pca.fit_transform(X)

        pcs = pd.DataFrame(scores, index=X.index, columns=["PC1", "PC2"])
        ratio = pca.explained_variance_ratio_

        print("Number of genes:", n)
        print("PC1:", round(ratio[0] * 100, 2))
        print("PC2:", round(ratio[1] * 100, 2))

        scatter_by(pcs, meta["condition"], "condition",ratio, f"PCA with {n} genes",OUT / f"pca_test_{n}.png")
    
    n_top = 2000  # TODO(student): does the choice of n_top change the picture?
    
    top = logcpm.var(axis=1).sort_values(ascending=False).index[:n_top]
    x = logcpm.loc[top].T
    x = x - x.mean(axis=0)
    pca = PCA(n_components=10)
    names = [f"PC{i + 1}" for i in range(10)]
    pcs = pd.DataFrame(pca.fit_transform(x), index=x.index, columns=names)
    ratio = pca.explained_variance_ratio_
    pd.DataFrame({"component": names, "variance_explained": ratio}).to_csv(
        OUT / "pca_variance.csv", index=False)
    pcs.to_csv(OUT / "pca_scores.csv")

    variables = ["condition"] + config.TECHNICAL_VARS + config.BIOLOGICAL_VARS + config.PATHOLOGY_VARS
    for var in variables:
        if var not in meta.columns:
            continue
        safe = var.replace("char:", "").replace(" ", "_").replace(".", "_")
        scatter_by(pcs, meta[var], var, ratio,
                   f"PCA of log2 CPM, top {n_top} variable genes, coloured by {var}",
                   OUT / f"pca_by_{safe}.png")
    print("figures written to", OUT)
    print("\nNext: fill worksheets/step2_qc.md")


if __name__ == "__main__":
    main()

# analyse : 
#plus le seuil augmente, plus le nombre de gènes conservés diminue.

#Test de 3 seuils  5, 10 et 20 :
# 5 : 21606 genes les 4 biomarqueurs sont gardés
# 10 : 19258 genes les 4 biomarqueurs sont gardés
# 20 : 17255 genes mais on perd LEUTX

# Test PCA avec 1000, 2000 et 5000 gene
# 1000 : PC1 = 61.80%, PC2 = 13.17%
# 2000 : PC1 = 63.86%, PC2 = 11.17%
# 5000 : PC1 = 64.67%, PC2 = 9.01%
# Les graphique restent similaire
# Les contrôles sont regrouper et les FSHD plus disperser
# On retrouve aussi les 2 points isolés dans les 3 PCA.
# Donc je garde 2000 gènes, car passer à 5000 ne change pas vraiment la structure du graphique.