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

import os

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
    # Decision (step 1, issue #22): join on the GEO `title`, not on `char:sample_id`.
    # By title all 43 count columns match (counts_header_check.txt). By sample_id, column
    # 01-0022-1 is lost: it is the GEO title of the record whose sample_id is 01-0022
    # (GSM3186680), the second library of that participant, which the authors kept.
    # JOIN_KEY lets anyone rerun the join with another column to see the check below fail:
    #   JOIN_KEY=char:sample_id uv run python scripts/step2_qc_exploration.py
    key = os.environ.get("JOIN_KEY", "title")
    meta = samples.set_index(key).reindex(counts.columns)
    # Recruitment site, read from the id prefix (01- Rochester, 32- Seattle): not a GEO
    # variable, but all controls come from one site, so I colour the PCA by it too.
    meta["site"] = pd.Series(meta.index, index=meta.index).str[:2].map({"01": "Rochester", "32": "Seattle"})
    # Reproducibility check (Part 2 of the report): the join must keep every sample. Every
    # count column needs one GEO record and every GEO record needs one count column. A silent
    # loss here (01-0022-1 with the sample_id key) would change every result downstream, so
    # the script stops with the names of the lost samples instead of printing a warning.
    no_record = [str(c) for c in counts.columns[meta["condition"].isna()]]
    no_counts = sorted(str(t) for t in set(samples[key].dropna()) - set(counts.columns))
    duplicated = [str(c) for c in counts.columns[counts.columns.duplicated()]]
    if no_record or no_counts or duplicated:
        raise SystemExit(
            f"[error] sample join on '{key}' lost samples. Count columns without a GEO record: "
            f"{no_record}; GEO records without a count column: {no_counts}; "
            f"duplicated columns: {duplicated}")
    print(f"[check] sample join on '{key}': {counts.shape[1]} count columns, "
          f"{len(samples)} GEO records, none lost")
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
    print(f"library size: min {lib.min() / 1e6:.1f} M ({lib.idxmin()}), "
          f"median {lib.median() / 1e6:.1f} M, max {lib.max() / 1e6:.1f} M ({lib.idxmax()})")

    # Gene filtering.
    # Decision: keep a gene when at least `min_samples` samples have `min_count` counts or
    # more, with min_samples = size of the smallest group (9 controls). The paper states no
    # filter. A gene expressed only in a subset of FSHD biopsies (as DUX4 targets are) can
    # still pass, because 9 of the 34 FSHD samples are enough.
    min_count = 10
    min_samples = int(meta["condition"].value_counts().min())
    n_expressing = (counts >= min_count).sum(axis=1)
    keep = n_expressing >= min_samples
    filtered = counts.loc[keep]
    # What the rule does to the four biomarker genes of the paper.
    gene_tbl = pd.read_csv(config.GENE_NAMES)
    id_to_symbol = dict(zip(gene_tbl["gene_id"], gene_tbl["gene_name"]))
    id_to_symbol.update(zip(gene_tbl["gene_id_noversion"], gene_tbl["gene_name"]))
    symbols = pd.Series([id_to_symbol.get(g, id_to_symbol.get(str(g).split(".")[0], "")) for g in counts.index],
                        index=counts.index)
    lines = []
    for gene in config.BIOMARKERS:
        ids = symbols.index[symbols == gene]
        if len(ids) == 0:
            lines.append(f"{gene}: not found in the counts")
            continue
        g = ids[0]
        n_fshd = int((counts.loc[g, meta["condition"] == "FSHD"] >= min_count).sum())
        n_ctrl = int((counts.loc[g, meta["condition"] == "Control"] >= min_count).sum())
        lines.append(f"{gene} ({g}): >= {min_count} counts in {n_fshd} FSHD and {n_ctrl} control samples, "
                     f"{'kept' if keep[g] else 'REMOVED'}")
    (OUT / "gene_filter.txt").write_text(
        f"rule: >= {min_count} counts in >= {min_samples} samples\n"
        f"genes before: {len(counts)}\ngenes after: {len(filtered)}\n"
        f"samples: {counts.shape[1]} ({(meta['condition'] == 'FSHD').sum()} FSHD, "
        f"{(meta['condition'] == 'Control').sum()} control)\n"
        "biomarkers:\n" + "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    print("\n".join(lines))
    print(f"genes kept: {len(filtered)} / {len(counts)}")
    filtered.to_csv(config.PROCESSED / "counts_filtered.csv")
    meta.to_csv(config.PROCESSED / "metadata.csv")

    # log2 CPM and PCA on the most variable genes.
    cpm = filtered / filtered.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 1)
    # Decision: n_top = 2000 for the figures. To check that the choice does not change the
    # picture, the same PCA is run with 500, 2000 and 5000 genes (pca_ntop_check.csv).
    ranked = logcpm.var(axis=1).sort_values(ascending=False).index
    rows = []
    for n in (500, 2000, 5000):
        xn = logcpm.loc[ranked[:n]].T
        pn = PCA(n_components=2, random_state=0).fit(xn - xn.mean(axis=0))
        sc = pd.DataFrame(pn.transform(xn - xn.mean(axis=0)), index=xn.index, columns=["PC1", "PC2"])
        cond = (meta["condition"] == "FSHD").astype(float)
        rows.append({"n_top": n, "PC1_variance": round(pn.explained_variance_ratio_[0], 3),
                     "PC2_variance": round(pn.explained_variance_ratio_[1], 3),
                     "abs_corr_PC1_condition": round(abs(np.corrcoef(sc["PC1"], cond)[0, 1]), 3),
                     "abs_corr_PC2_condition": round(abs(np.corrcoef(sc["PC2"], cond)[0, 1]), 3)})
    check = pd.DataFrame(rows)
    check.to_csv(OUT / "pca_ntop_check.csv", index=False)
    print(check.to_string(index=False))
    n_top = 2000
    top = ranked[:n_top]
    x = logcpm.loc[top].T
    x = x - x.mean(axis=0)
    pca = PCA(n_components=10, random_state=0)
    names = [f"PC{i + 1}" for i in range(10)]
    pcs = pd.DataFrame(pca.fit_transform(x), index=x.index, columns=names)
    ratio = pca.explained_variance_ratio_
    pd.DataFrame({"component": names, "variance_explained": ratio}).to_csv(
        OUT / "pca_variance.csv", index=False)
    pcs.to_csv(OUT / "pca_scores.csv")

    variables = ["condition", "site"] + config.TECHNICAL_VARS + config.BIOLOGICAL_VARS + config.PATHOLOGY_VARS
    for var in variables:
        if var not in meta.columns:
            continue
        safe = var.replace("char:", "").replace(" ", "_").replace(".", "_")
        scatter_by(pcs, meta[var], var, ratio,
                   f"PCA of log2 CPM, top {n_top} variable genes, coloured by {var}",
                   OUT / f"pca_by_{safe}.png")
    print(pd.DataFrame({"component": names[:3], "variance_explained": ratio[:3].round(3)}).to_string(index=False))
    # Samples at the extremes of PC1 and PC2 (to compare with the two outliers of Figure 3).
    for pc in ("PC1", "PC2"):
        order = pcs[pc].sort_values()
        print(f"{pc} lowest: {list(order.index[:3])}  highest: {list(order.index[-3:])}")
    print("figures written to", OUT)
    print("\nNext: fill worksheets/step2_qc.md")


if __name__ == "__main__":
    main()