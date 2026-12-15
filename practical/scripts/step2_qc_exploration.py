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
    # Decision (see results/step1_audit/counts_header_check.txt and worksheets/step1_audit.md):
    # `char:sample_id` records GSM3186680 as "01-0022" whereas both the counts header and GEO
    # `title` record it as "01-0022-1", so joining on `char:sample_id` silently drops one Group 3
    # FSHD biopsy. Joining on `title` aligns all 43/43 samples without loss.
    key = "title"
    if samples[key].duplicated().any():
        raise ValueError(f"Duplicate sample identifiers in metadata column '{key}'")
    meta = samples.set_index(key).reindex(counts.columns)
    missing = meta["condition"].isna()
    if missing.any():
        raise ValueError(
            f"Join integrity check failed: {missing.sum()} count column(s) have no GEO record "
            f"under '{key}': {list(counts.columns[missing])}"
        )
    if len(meta) != len(samples):
        raise ValueError(
            f"Sample count mismatch after join: {len(meta)} aligned vs {len(samples)} in GEO"
        )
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

    # Library sizes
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
    # Decision: keep genes with >= 10 raw counts in >= 5 samples. Five is the size of the
    # smallest FSHD subgroup tested in Step 3 (Group 2, n=5; Group 4 has n=6). Using the
    # default min_samples=9 (Control group size) would risk discarding DUX4-regulated genes
    # expressed only in Group 4 (n=6) and puts LEUTX (10 samples >= 10) right on the boundary.
    min_count = 10
    min_samples = 5
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    filtered = counts.loc[keep]

    # Verify the four DUX4 biomarker genes pass the chosen filter.
    gene_names = pd.read_csv(config.GENE_NAMES)
    bio_rows = gene_names[gene_names["gene_name"].isin(config.BIOMARKERS)]
    bio_status = []
    for _, row in bio_rows.iterrows():
        gid = row["gene_id"]
        n_pass = int((counts.loc[gid] >= min_count).sum()) if gid in counts.index else 0
        kept = bool(gid in filtered.index)
        bio_status.append(f"  {row['gene_name']} ({gid}): {n_pass}/43 samples >= {min_count} -> kept={kept}")

    (OUT / "gene_filter.txt").write_text(
        f"rule: >= {min_count} counts in >= {min_samples} samples (smallest analyzed group: G2, n=5)\n"
        f"samples: {counts.shape[1]} (0 dropped; joined on GEO 'title')\n"
        f"genes before: {len(counts)}\ngenes after: {len(filtered)}\n"
        f"biomarkers:\n" + "\n".join(bio_status) + "\n",
        encoding="utf-8",
    )
    print(f"genes kept: {len(filtered)} / {len(counts)}")
    print("\n".join(bio_status))
    filtered.to_csv(config.PROCESSED / "counts_filtered.csv")
    meta.to_csv(config.PROCESSED / "metadata.csv")

    # log2 CPM and PCA on the most variable genes.
    cpm = filtered / filtered.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 1)
    n_top = 2000  # Sensitivity checked against n_top=500, 5000, and all genes below.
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

    # Sensitivity check: compare PC1/PC2 across n_top = 500, 2000, 5000, all filtered genes.
    sens_rows = []
    for k_top in [500, 2000, 5000, len(logcpm)]:
        idx_k = logcpm.var(axis=1).sort_values(ascending=False).index[:k_top]
        xk = logcpm.loc[idx_k].T
        xk = xk - xk.mean(axis=0)
        pk = PCA(n_components=2).fit(xk)
        sc = pk.transform(xk)
        sens_rows.append({
            "n_top": k_top,
            "pc1_var": round(float(pk.explained_variance_ratio_[0]), 4),
            "pc2_var": round(float(pk.explained_variance_ratio_[1]), 4),
            "abs_corr_pc1_vs_2000": round(abs(float(np.corrcoef(sc[:, 0], pcs["PC1"])[0, 1])), 4),
            "abs_corr_pc2_vs_2000": round(abs(float(np.corrcoef(sc[:, 1], pcs["PC2"])[0, 1])), 4),
        })
    pd.DataFrame(sens_rows).to_csv(OUT / "pca_ntop_sensitivity.csv", index=False)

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
