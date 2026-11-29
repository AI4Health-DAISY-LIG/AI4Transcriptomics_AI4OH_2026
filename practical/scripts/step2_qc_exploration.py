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
    # Join on GEO `title` (43/43 match) rather than `char:sample_id` (42/43 match), because
    # GSM3186680 has count column / title `01-0022-1` while `char:sample_id` is `01-0022`.
    key = "title" if "title" in samples.columns else "char:sample_id"
    meta = samples.set_index(key).reindex(counts.columns)
    missing = meta["condition"].isna()
    if missing.any():
        print(f"[warn] {missing.sum()} count column(s) dropped, no GEO record under that name: "
              f"{list(counts.columns[missing])}")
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
    for sample_id in pcs.index[pcs["PC1"] > 80]:
        x_val = pcs.loc[sample_id, "PC1"]
        y_val = pcs.loc[sample_id, "PC2"]
        ha = "right" if x_val > 100 else "left"
        dx = -5 if x_val > 100 else 4
        ax.annotate(
            str(sample_id),
            (x_val, y_val),
            xytext=(dx, 4),
            textcoords="offset points",
            ha=ha,
            fontsize=7,
        )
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
    # Decision (see worksheets/step2_qc.md): keep genes with >= 10 counts in >= 5 samples,
    # matching the smallest subgroup tested in step 3 (Group 2, n = 5; Group 4, n = 6).
    # This retains all 4 DUX4 biomarkers (including LEUTX, which has >= 10 counts in 10 samples)
    # and avoids discarding Group 2/4-specific genes that min_samples = 9 could drop.
    min_count = 10
    min_samples = 5
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    filtered = counts.loc[keep]

    # Check biomarker survival under the chosen filter.
    gnames = pd.read_csv(config.GENE_NAMES)
    bm_lines = ["biomarker check:"]
    for sym in config.BIOMARKERS:
        match = gnames.loc[gnames["gene_name"] == sym, "gene_id"]
        if match.empty or match.iloc[0] not in counts.index:
            bm_lines.append(f"  {sym}: not found in raw counts")
            continue
        gid = match.iloc[0]
        n_pass = int((counts.loc[gid] >= min_count).sum())
        kept = bool(keep.loc[gid])
        bm_lines.append(f"  {sym} ({gid}): >= {min_count} counts in {n_pass}/{counts.shape[1]} samples -> kept={kept}")

    (OUT / "gene_filter.txt").write_text(
        f"rule: >= {min_count} counts in >= {min_samples} samples (smallest Step 3 subgroup: G2, n=5)\n"
        f"samples: {counts.shape[1]}\n"
        f"genes before: {len(counts)}\ngenes after: {len(filtered)}\n"
        + "\n".join(bm_lines) + "\n",
        encoding="utf-8",
    )
    print(f"genes kept: {len(filtered)} / {len(counts)}")
    print("\n".join(bm_lines))
    filtered.to_csv(config.PROCESSED / "counts_filtered.csv")
    meta.to_csv(config.PROCESSED / "metadata.csv")

    # log2 CPM and PCA on the most variable genes.
    cpm = filtered / filtered.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 1)

    # Sensitivity check across n_top values (500, 1000, 2000, 5000, all filtered genes).
    sens_rows = []
    score_num = pd.to_numeric(meta[config.SCORE_COL], errors="coerce")
    for k in [500, 1000, 2000, 5000, len(filtered)]:
        top_k = logcpm.var(axis=1).sort_values(ascending=False).index[:k]
        xk = logcpm.loc[top_k].T
        xk = xk - xk.mean(axis=0)
        pk = PCA(n_components=3)
        sc_k = pd.DataFrame(pk.fit_transform(xk), index=xk.index, columns=["PC1", "PC2", "PC3"])
        rk = pk.explained_variance_ratio_
        sens_rows.append({
            "n_top": k,
            "PC1_var": round(float(rk[0]), 4),
            "PC2_var": round(float(rk[1]), 4),
            "PC3_var": round(float(rk[2]), 4),
            "spearman_PC1_score": round(float(sc_k["PC1"].corr(score_num, method="spearman")), 3),
            "spearman_PC2_score": round(float(sc_k["PC2"].corr(score_num, method="spearman")), 3),
        })
    pd.DataFrame(sens_rows).to_csv(OUT / "pca_ntop_sensitivity.csv", index=False)

    n_top = 2000  # Stable across 500..all genes (see pca_ntop_sensitivity.csv)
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
