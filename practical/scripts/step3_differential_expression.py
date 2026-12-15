"""Step 3: differential expression with PyDESeq2 on raw counts.

Inputs:  data/processed/counts_filtered.csv and metadata.csv (from step 2)
Outputs (results/step3_de/):
  de_FSHD_vs_Control.csv        all FSHD biopsies against the controls
  de_G<k>_vs_Control.csv        each group of the paper (1 to 4) against the controls
  summary.txt                   design, samples per level, genes tested and significant
  ma_<tag>.png, volcano_<tag>.png, pvalue_histogram_<tag>.png

Decisions marked TODO(student) are yours. Record them in worksheets/step3_de.md.

Run:  uv run python scripts/step3_differential_expression.py
"""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

import config  # noqa: E402

BASE = config.RESULTS / "step3_de"
OUT = BASE
ALPHA = 0.05

# Decision: run BOTH designs and compare them. False fits "~ <factor>"; True fits
# "~ batch + <factor>". Batch is partly confounded with the condition (batches I and II
# hold no control, crosstab_batch.csv) and with the groups (batch I is mostly group 4),
# and PC1 differs by batch (step 2). Results go to results/step3_de/no_batch/ and
# results/step3_de/with_batch/, and overlap.csv counts the genes found by one or both.
ADJUST_FOR_BATCH = False
DESIGNS = {"no_batch": False, "with_batch": True}


def plots(res: pd.DataFrame, sig: pd.DataFrame, tag: str) -> None:
    label = res["gene_name"] if "gene_name" in res.columns else res.index.to_series()
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(np.log10(res["baseMean"] + 1), res["log2FoldChange"], s=4, c="lightgrey")
    ax.scatter(np.log10(sig["baseMean"] + 1), sig["log2FoldChange"], s=4, c="tab:red")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("log10(base mean + 1)")
    ax.set_ylabel(f"log2 fold change {tag}")
    ax.set_title(f"MA plot ({len(sig)} genes with padj < {ALPHA})")
    fig.tight_layout()
    fig.savefig(OUT / f"ma_{tag}.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(res["log2FoldChange"], -np.log10(res["pvalue"]), s=4, c="lightgrey")
    ax.scatter(sig["log2FoldChange"], -np.log10(sig["pvalue"]), s=4, c="tab:red")
    for gene in sig.index[:15]:
        xy = (sig.loc[gene, "log2FoldChange"], -np.log10(sig.loc[gene, "pvalue"]))
        ax.annotate(str(label.loc[gene]), xy, fontsize=6)
    ax.set_xlabel(f"log2 fold change {tag}")
    ax.set_ylabel("-log10 p-value")
    fig.tight_layout()
    fig.savefig(OUT / f"volcano_{tag}.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(res["pvalue"].dropna(), bins=50)
    ax.set_xlabel("p-value")
    ax.set_ylabel("genes")
    ax.set_title(tag)
    fig.tight_layout()
    fig.savefig(OUT / f"pvalue_histogram_{tag}.png", dpi=150)
    plt.close(fig)


def run(x: pd.DataFrame, meta: pd.DataFrame, factor: str, names: pd.Series | None) -> list[str]:
    """Fit one model for `factor` and test each of its levels against the controls."""
    meta = meta[meta[factor].notna()]
    x = x.loc[meta.index]
    design = f"~ batch + {factor}" if ADJUST_FOR_BATCH else f"~ {factor}"
    dds = DeseqDataSet(counts=x, metadata=meta[[factor, "batch"]], design=design, quiet=True)
    dds.deseq2()
    lines = [f"design: {design}",
             "samples per level: " + ", ".join(f"{k}={v}" for k, v in meta[factor].value_counts().sort_index().items())]
    for level in sorted(set(meta[factor]) - {config.REFERENCE_LEVEL}):
        tag = f"{level}_vs_{config.REFERENCE_LEVEL}"
        stats = DeseqStats(dds, contrast=[factor, level, config.REFERENCE_LEVEL], alpha=ALPHA, quiet=True)
        stats.summary()
        res = stats.results_df
        if names is not None:
            res.insert(0, "gene_name", names.reindex(res.index))
        res = res.sort_values("padj")
        res.to_csv(OUT / f"de_{tag}.csv", float_format="%.5g")
        sig = res[res["padj"] < ALPHA]
        n_up = int((sig["log2FoldChange"] > 0).sum())
        lines.append(f"[{tag}] genes tested: {len(res)}  padj < {ALPHA}: {len(sig)}  "
                     f"up: {n_up}  down: {len(sig) - n_up}")
        plots(res, sig, tag)
    return lines


def main() -> None:
    global OUT, ADJUST_FOR_BATCH
    OUT.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0).loc[counts.columns]
    names = None
    if config.GENE_NAMES.exists():
        names = pd.read_csv(config.GENE_NAMES, index_col="gene_id")["gene_name"]

    # PyDESeq2 wants samples in rows, genes in columns, integer counts.
    x = counts.T.round().astype(int)
    meta = meta.copy()
    meta["condition"] = meta["condition"].astype(str)
    meta["batch"] = meta["char:batch"].astype(str)

    # The paper does not test all FSHD biopsies against the controls. It splits them into
    # four groups by biomarker expression and tests each group against the controls.
    # TODO(student): the groups below are the authors' own (rnaseq.rank on GEO). They were
    # built from DUX4 target genes. Say in your report what that does to a test of DUX4
    # target genes between a group and the controls.
    rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    meta["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())
    meta.loc[meta["condition"] == config.REFERENCE_LEVEL, "group"] = config.REFERENCE_LEVEL

    all_summary = []
    for label, adjust in DESIGNS.items():
        OUT = BASE / label
        OUT.mkdir(parents=True, exist_ok=True)
        ADJUST_FOR_BATCH = adjust
        summary = [f"samples: {x.shape[0]}  genes: {x.shape[1]}", ""]
        summary += run(x, meta, "condition", names) + [""]
        summary += run(x, meta, "group", names)
        (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
        all_summary += [f"===== {label} =====", *summary, ""]
        print(f"===== {label} =====")
        print("\n".join(summary))

    # Overlap of significant genes between the two designs, per comparison.
    rows = []
    for f in sorted((BASE / "no_batch").glob("de_*.csv")):
        a = pd.read_csv(f, index_col=0)
        b = pd.read_csv(BASE / "with_batch" / f.name, index_col=0)
        sa = set(a.index[a["padj"] < ALPHA])
        sb = set(b.index[b["padj"] < ALPHA])
        rows.append({"comparison": f.stem.replace("de_", ""), "no_batch": len(sa), "with_batch": len(sb),
                     "both": len(sa & sb), "no_batch_only": len(sa - sb), "with_batch_only": len(sb - sa)})
    overlap = pd.DataFrame(rows)
    overlap.to_csv(BASE / "overlap.csv", index=False)
    print("\n" + overlap.to_string(index=False))

    # Top 10 genes of the FSHD vs Control comparison (no batch), and the four biomarkers.
    top = pd.read_csv(BASE / "no_batch" / "de_FSHD_vs_Control.csv", index_col=0)
    cols = [c for c in ["gene_name", "baseMean", "log2FoldChange", "padj"] if c in top.columns]
    lines = ["Top 10 genes, FSHD vs Control, design ~ condition:", top[cols].head(10).round(4).to_string(), ""]
    if "gene_name" in top.columns:
        for f in sorted((BASE / "no_batch").glob("de_*.csv")):
            t = pd.read_csv(f, index_col=0)
            bm = t[t["gene_name"].isin(config.BIOMARKERS)][cols]
            lines += [f"Biomarkers in {f.stem}:", bm.round(4).to_string(), ""]
    (BASE / "top_genes.txt").write_text("\n".join(lines), encoding="utf-8")
    (BASE / "summary.txt").write_text("\n".join(all_summary) + "\n" + overlap.to_string(index=False), encoding="utf-8")
    print("\n".join(lines))
    print("\nNext: fill worksheets/step3_de.md")


if __name__ == "__main__":
    main()