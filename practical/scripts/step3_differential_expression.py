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

# Primary design: adjust for sequencing batch ("~ batch + <factor>") because Step 1
# showed unbalanced batch assignment (Batches I and II have zero controls) and Step 2
# showed batch-linked library depth differences (Batch III median 71.8M vs Batch IV 28.0M).
# We also run the unadjusted design ("~ <factor>") below to quantify sensitivity and write
# results/step3_de/design_comparison.csv.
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
    save_outputs: bool = True,
) -> tuple[list[str], dict[str, pd.DataFrame]]:
    """Fit one model for `factor` and test each of its levels against the controls."""
    meta = meta[meta[factor].notna()]
    x = x.loc[meta.index]
    design = f"~ batch + {factor}" if adjust_for_batch else f"~ {factor}"
    dds = DeseqDataSet(counts=x, metadata=meta[[factor, "batch"]], design=design, quiet=True)
    dds.deseq2()
    lines = [f"design: {design}",
             "samples per level: " + ", ".join(f"{k}={v}" for k, v in meta[factor].value_counts().sort_index().items())]
    results: dict[str, pd.DataFrame] = {}
    for level in sorted(set(meta[factor]) - {config.REFERENCE_LEVEL}):
        tag = f"{level}_vs_{config.REFERENCE_LEVEL}"
        stats = DeseqStats(dds, contrast=[factor, level, config.REFERENCE_LEVEL], alpha=ALPHA, quiet=True)
        stats.summary()
        res = stats.results_df
        if names is not None:
            res.insert(0, "gene_name", names.reindex(res.index))
        res = res.sort_values("padj")
        results[tag] = res
        sig = res[res["padj"] < ALPHA]
        n_up = int((sig["log2FoldChange"] > 0).sum())
        lines.append(f"[{tag}] genes tested: {len(res)}  padj < {ALPHA}: {len(sig)}  "
                     f"up: {n_up}  down: {len(sig) - n_up}")
        if save_outputs:
            res.to_csv(OUT / f"de_{tag}.csv", float_format="%.5g")
            plots(res, sig, tag)
    return lines, results


def compare_designs(
    primary: dict[str, pd.DataFrame],
    alternative: dict[str, pd.DataFrame],
    primary_is_batch: bool,
) -> pd.DataFrame:
    """Compare significant gene calls and LFC rank agreement with vs. without batch."""
    rows = []
    for tag in primary:
        with_b = primary[tag] if primary_is_batch else alternative[tag]
        no_b = alternative[tag] if primary_is_batch else primary[tag]
        sig_with = set(with_b.index[with_b["padj"] < ALPHA])
        sig_no = set(no_b.index[no_b["padj"] < ALPHA])
        common = with_b.index.intersection(no_b.index)
        lfc_r = with_b.loc[common, "log2FoldChange"].corr(
            no_b.loc[common, "log2FoldChange"], method="spearman"
        )
        rows.append({
            "contrast": tag,
            "sig_no_batch": len(sig_no),
            "sig_with_batch": len(sig_with),
            "sig_both": len(sig_no & sig_with),
            "sig_no_batch_only": len(sig_no - sig_with),
            "sig_with_batch_only": len(sig_with - sig_no),
            "lfc_spearman": round(float(lfc_r), 4),
        })
    return pd.DataFrame(rows)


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

    # The paper splits FSHD biopsies into four groups by DUX4 biomarker expression
    # (rnaseq.rank on GEO) and tests each group against controls. Note the double-dipping
    # circularity when testing DUX4 target genes on groups defined by those same genes.
    rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    meta["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())
    meta.loc[meta["condition"] == config.REFERENCE_LEVEL, "group"] = config.REFERENCE_LEVEL

    summary = [f"samples: {x.shape[0]}  genes: {x.shape[1]}", ""]
    lines_cond, res_cond = run(x, meta, "condition", names, adjust_for_batch=ADJUST_FOR_BATCH, save_outputs=True)
    lines_grp, res_grp = run(x, meta, "group", names, adjust_for_batch=ADJUST_FOR_BATCH, save_outputs=True)
    summary += lines_cond + [""] + lines_grp + [""]

    # Sensitivity check: run the complementary design (without batch) without overwriting primary outputs.
    _, alt_cond = run(x, meta, "condition", names, adjust_for_batch=not ADJUST_FOR_BATCH, save_outputs=False)
    _, alt_grp = run(x, meta, "group", names, adjust_for_batch=not ADJUST_FOR_BATCH, save_outputs=False)
    comp = compare_designs({**res_cond, **res_grp}, {**alt_cond, **alt_grp}, ADJUST_FOR_BATCH)
    comp.to_csv(OUT / "design_comparison.csv", index=False)
    summary += ["[sensitivity] comparison of ~ <factor> vs. ~ batch + <factor> (padj < 0.05):",
                comp.to_string(index=False)]

    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step3_de.md.")


if __name__ == "__main__":
    main()
