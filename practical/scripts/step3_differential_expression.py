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

OUT = config.RESULTS / "step3_de"
ALPHA = 0.05

# Decision (see results/step1_audit/crosstab_batch.csv, results/step3_de/design_comparison.csv,
# and worksheets/step3_de.md): keep `~ batch + <factor>` (True) as the primary design to control
# the unbalanced sequencing batch confounder (Batches I & II have 0 controls; Batch III has ~2.5x
# higher library depth than Batch IV). The script also fits `~ <factor>` for comparison and writes
# design_comparison.csv and design_comparison_genes.csv.
ADJUST_FOR_BATCH = True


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


def run(
    x: pd.DataFrame,
    meta: pd.DataFrame,
    factor: str,
    names: pd.Series | None,
    adjust_for_batch: bool = ADJUST_FOR_BATCH,
    write_outputs: bool = True,
) -> tuple[list[str], dict[str, pd.DataFrame]]:
    """Fit one model for `factor` and test each of its levels against the controls."""
    meta = meta[meta[factor].notna()]
    x = x.loc[meta.index]
    design = f"~ batch + {factor}" if adjust_for_batch else f"~ {factor}"
    dds = DeseqDataSet(counts=x, metadata=meta[[factor, "batch"]], design=design, quiet=True)
    dds.deseq2()
    lines = [
        f"design: {design}",
        "samples per level: "
        + ", ".join(f"{k}={v}" for k, v in meta[factor].value_counts().sort_index().items()),
    ]
    tables: dict[str, pd.DataFrame] = {}
    for level in sorted(set(meta[factor]) - {config.REFERENCE_LEVEL}):
        tag = f"{level}_vs_{config.REFERENCE_LEVEL}"
        stats = DeseqStats(
            dds, contrast=[factor, level, config.REFERENCE_LEVEL], alpha=ALPHA, quiet=True
        )
        stats.summary()
        res = stats.results_df.copy()
        if names is not None:
            res.insert(0, "gene_name", names.reindex(res.index))
        res = res.sort_values("padj")
        tables[tag] = res
        sig = res[res["padj"] < ALPHA]
        n_up = int((sig["log2FoldChange"] > 0).sum())
        lines.append(
            f"[{tag}] genes tested: {len(res)}  padj < {ALPHA}: {len(sig)}  "
            f"up: {n_up}  down: {len(sig) - n_up}"
        )
        if write_outputs:
            res.to_csv(OUT / f"de_{tag}.csv", float_format="%.5g")
            plots(res, sig, tag)
    return lines, tables


def compare_designs(
    res_no_batch: dict[str, pd.DataFrame], res_with_batch: dict[str, pd.DataFrame]
) -> list[str]:
    """Compare significant genes and log2FC between `~ factor` and `~ batch + factor`."""
    rows = []
    gene_rows = []
    for tag in res_with_batch:
        r0 = res_no_batch[tag]
        r1 = res_with_batch[tag]
        s0 = set(r0.index[r0["padj"] < ALPHA])
        s1 = set(r1.index[r1["padj"] < ALPHA])
        both = s0 & s1
        only0 = s0 - s1
        only1 = s1 - s0
        union = s0 | s1
        rows.append({
            "contrast": tag,
            "sig_no_batch": len(s0),
            "sig_with_batch": len(s1),
            "sig_both": len(both),
            "sig_no_batch_only": len(only0),
            "sig_with_batch_only": len(only1),
            "jaccard": round(len(both) / len(union), 4) if union else 0.0,
            "lfc_spearman": round(
                float(r0["log2FoldChange"].corr(r1.loc[r0.index, "log2FoldChange"], method="spearman")),
                4,
            ),
        })
        if tag == f"FSHD_vs_{config.REFERENCE_LEVEL}":
            for status, subset, order_df in [
                ("lost_after_batch", only0, r0),
                ("gained_after_batch", only1, r1),
            ]:
                for gid in order_df.loc[list(subset)].sort_values("padj").head(15).index:
                    gene_rows.append({
                        "contrast": tag,
                        "status": status,
                        "gene_id": gid,
                        "gene_name": r1.loc[gid, "gene_name"],
                        "l2fc_no_batch": round(float(r0.loc[gid, "log2FoldChange"]), 3),
                        "padj_no_batch": r0.loc[gid, "padj"],
                        "l2fc_with_batch": round(float(r1.loc[gid, "log2FoldChange"]), 3),
                        "padj_with_batch": r1.loc[gid, "padj"],
                    })
    comp_df = pd.DataFrame(rows)
    comp_df.to_csv(OUT / "design_comparison.csv", index=False)
    pd.DataFrame(gene_rows).to_csv(OUT / "design_comparison_genes.csv", index=False)
    return ["", "Design comparison (~ factor vs ~ batch + factor):", comp_df.to_string(index=False)]


def main() -> None:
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
    # Note (see worksheets/step3_de.md): because groups G1-G4 were built from DUX4 target
    # expression, testing DUX4 targets between these groups and controls is circular
    # ("double dipping") and inflates significance for DUX4-regulated genes.
    rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    meta["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())
    meta.loc[meta["condition"] == config.REFERENCE_LEVEL, "group"] = config.REFERENCE_LEVEL

    summary = [f"samples: {x.shape[0]}  genes: {x.shape[1]}", ""]
    lines_c, res_c_primary = run(x, meta, "condition", names, adjust_for_batch=ADJUST_FOR_BATCH, write_outputs=True)
    lines_g, res_g_primary = run(x, meta, "group", names, adjust_for_batch=ADJUST_FOR_BATCH, write_outputs=True)
    summary += lines_c + [""] + lines_g

    # Fit the alternative design (without batch) to quantify sensitivity to batch adjustment.
    _, res_c_alt = run(x, meta, "condition", names, adjust_for_batch=not ADJUST_FOR_BATCH, write_outputs=False)
    _, res_g_alt = run(x, meta, "group", names, adjust_for_batch=not ADJUST_FOR_BATCH, write_outputs=False)
    primary = {**res_c_primary, **res_g_primary}
    alt = {**res_c_alt, **res_g_alt}
    res_with_batch, res_no_batch = (primary, alt) if ADJUST_FOR_BATCH else (alt, primary)
    summary += compare_designs(res_no_batch, res_with_batch)

    (OUT / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step3_de.md")


if __name__ == "__main__":
    main()
