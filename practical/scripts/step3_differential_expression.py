"""Step 3: differential expression with PyDESeq2 and batch-design comparison."""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import config
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

OUT = config.RESULTS / "step3_de"
ALPHA = 0.05
ADJUST_FOR_BATCH = True  # Primary model adjusts for unbalanced sequencing batches.


class DifferentialExpressionRunner:
    """Fits PyDESeq2 models, generates diagnostic plots, and compares batch designs."""

    def __init__(self, alpha: float = ALPHA, adjust_for_batch: bool = ADJUST_FOR_BATCH) -> None:
        self.alpha = alpha
        self.adjust_for_batch = adjust_for_batch

    def load_inputs(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series | None]:
        counts = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
        meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0).loc[counts.columns].copy()
        names = None
        if config.GENE_NAMES.exists():
            names = pd.read_csv(config.GENE_NAMES, index_col="gene_id")["gene_name"]

        x = counts.T.round().astype(int)
        meta["condition"] = meta["condition"].astype(str)
        meta["batch"] = meta["char:batch"].astype(str)

        # Group labels (G1-G4) come from DUX4 target scores; group DE is exploratory.
        rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
        meta["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())
        meta.loc[meta["condition"] == config.REFERENCE_LEVEL, "group"] = config.REFERENCE_LEVEL
        return x, meta, names

    def fit_factor(
        self,
        x: pd.DataFrame,
        meta: pd.DataFrame,
        factor: str,
        names: pd.Series | None,
        adjust_for_batch: bool,
        write_outputs: bool = True,
    ) -> tuple[list[str], dict[str, pd.DataFrame]]:
        sub_meta = meta[meta[factor].notna()]
        sub_x = x.loc[sub_meta.index]
        design = f"~ batch + {factor}" if adjust_for_batch else f"~ {factor}"

        dds = DeseqDataSet(counts=sub_x, metadata=sub_meta[[factor, "batch"]], design=design, quiet=True)
        dds.deseq2()

        counts_str = ", ".join(
            f"{k}={v}" for k, v in sub_meta[factor].value_counts().sort_index().items()
        )
        lines = [f"design: {design}", f"samples per level: {counts_str}"]
        tables: dict[str, pd.DataFrame] = {}

        for level in sorted(set(sub_meta[factor]) - {config.REFERENCE_LEVEL}):
            tag = f"{level}_vs_{config.REFERENCE_LEVEL}"
            stats = DeseqStats(
                dds, contrast=[factor, level, config.REFERENCE_LEVEL], alpha=self.alpha, quiet=True
            )
            stats.summary()
            res = stats.results_df.copy()
            if names is not None:
                res.insert(0, "gene_name", names.reindex(res.index))
            res = res.sort_values("padj")
            tables[tag] = res

            sig = res[res["padj"] < self.alpha]
            n_up = int((sig["log2FoldChange"] > 0).sum())
            lines.append(
                f"[{tag}] genes tested: {len(res)}  padj < {self.alpha}: {len(sig)}  "
                f"up: {n_up}  down: {len(sig) - n_up}"
            )
            if write_outputs:
                res.to_csv(OUT / f"de_{tag}.csv", float_format="%.5g")
                self._save_plots(res, sig, tag)
        return lines, tables

    def _save_plots(self, res: pd.DataFrame, sig: pd.DataFrame, tag: str) -> None:
        label = res["gene_name"] if "gene_name" in res.columns else res.index.to_series()

        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(np.log10(res["baseMean"] + 1), res["log2FoldChange"], s=4, c="lightgrey")
        ax.scatter(np.log10(sig["baseMean"] + 1), sig["log2FoldChange"], s=4, c="tab:red")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("log10(base mean + 1)")
        ax.set_ylabel(f"log2 fold change {tag}")
        ax.set_title(f"MA plot ({len(sig)} genes with padj < {self.alpha})")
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

    def compare_designs(
        self,
        res_no_batch: dict[str, pd.DataFrame],
        res_with_batch: dict[str, pd.DataFrame],
    ) -> list[str]:
        rows, gene_rows = [], []
        for tag, r1 in res_with_batch.items():
            r0 = res_no_batch[tag]
            s0 = set(r0.index[r0["padj"] < self.alpha])
            s1 = set(r1.index[r1["padj"] < self.alpha])
            both, only0, only1, union = s0 & s1, s0 - s1, s1 - s0, s0 | s1
            lfc_corr = float(r0["log2FoldChange"].corr(r1.loc[r0.index, "log2FoldChange"], method="spearman"))

            rows.append({
                "contrast": tag,
                "sig_no_batch": len(s0),
                "sig_with_batch": len(s1),
                "sig_both": len(both),
                "sig_no_batch_only": len(only0),
                "sig_with_batch_only": len(only1),
                "jaccard": round(len(both) / len(union), 4) if union else 0.0,
                "lfc_spearman": round(lfc_corr, 4),
            })

            if tag == f"FSHD_vs_{config.REFERENCE_LEVEL}":
                for status, subset, ref in (
                    ("lost_after_batch", only0, r0),
                    ("gained_after_batch", only1, r1),
                ):
                    for gid in ref.loc[list(subset)].sort_values("padj").head(15).index:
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

    def run(self) -> None:
        OUT.mkdir(parents=True, exist_ok=True)
        x, meta, names = self.load_inputs()
        summary = [f"samples: {x.shape[0]}  genes: {x.shape[1]}", ""]

        lines_c, res_c_main = self.fit_factor(x, meta, "condition", names, self.adjust_for_batch, True)
        lines_g, res_g_main = self.fit_factor(x, meta, "group", names, self.adjust_for_batch, True)
        summary += lines_c + [""] + lines_g

        # Fit alternative design for sensitivity comparison.
        _, res_c_alt = self.fit_factor(x, meta, "condition", names, not self.adjust_for_batch, False)
        _, res_g_alt = self.fit_factor(x, meta, "group", names, not self.adjust_for_batch, False)

        primary, alt = {**res_c_main, **res_g_main}, {**res_c_alt, **res_g_alt}
        with_batch, no_batch = (primary, alt) if self.adjust_for_batch else (alt, primary)
        summary += self.compare_designs(no_batch, with_batch)

        (OUT / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print("\n".join(summary))


def main() -> None:
    DifferentialExpressionRunner().run()


if __name__ == "__main__":
    main()
