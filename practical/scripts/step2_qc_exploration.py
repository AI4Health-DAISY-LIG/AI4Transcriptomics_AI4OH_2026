"""Step 2: QC, gene filtering, and PCA on raw counts."""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import config
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

OUT = config.RESULTS / "step2_qc"
AUDIT = config.RESULTS / "step1_audit"


class QCExplorer:
    """Runs sample alignment, library QC, low-count filtering, and PCA."""

    def __init__(self, min_count: int = 10, min_samples: int = 5, n_top: int = 2000) -> None:
        self.min_count = min_count
        self.min_samples = min_samples
        self.n_top = n_top

    def load_counts(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)
        samples = pd.read_csv(AUDIT / "sample_table.csv")
        # Join on title (43/43 match) so GSM3186680 (01-0022-1) is not dropped.
        key = "title" if "title" in samples.columns else "char:sample_id"
        meta = samples.set_index(key).reindex(counts.columns)
        missing = meta["condition"].isna()
        if missing.any():
            print(f"[warn] dropped {missing.sum()} unmatched column(s): {list(counts.columns[missing])}")
            counts = counts.loc[:, ~missing]
            meta = meta.loc[counts.columns]
        return counts, meta

    def plot_library_sizes(self, counts: pd.DataFrame, meta: pd.DataFrame) -> None:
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

    def filter_genes(self, counts: pd.DataFrame) -> pd.DataFrame:
        # Match smallest Step 3 subgroup (G2, n=5) to retain subgroup-specific biomarkers.
        keep = (counts >= self.min_count).sum(axis=1) >= self.min_samples
        filtered = counts.loc[keep]
        bm_lines = self._check_biomarkers(counts, keep)

        report = (
            f"rule: >= {self.min_count} counts in >= {self.min_samples} samples "
            f"(smallest Step 3 subgroup: G2, n=5)\n"
            f"samples: {counts.shape[1]}\n"
            f"genes before: {len(counts)}\ngenes after: {len(filtered)}\n"
            + "\n".join(bm_lines)
            + "\n"
        )
        (OUT / "gene_filter.txt").write_text(report, encoding="utf-8")
        print(f"genes kept: {len(filtered)} / {len(counts)}")
        print("\n".join(bm_lines))
        return filtered

    def _check_biomarkers(self, counts: pd.DataFrame, keep: pd.Series) -> list[str]:
        gnames = pd.read_csv(config.GENE_NAMES)
        lines = ["biomarker check:"]
        for sym in config.BIOMARKERS:
            match = gnames.loc[gnames["gene_name"] == sym, "gene_id"]
            if match.empty or match.iloc[0] not in counts.index:
                lines.append(f"  {sym}: not found in raw counts")
                continue
            gid = match.iloc[0]
            n_pass = int((counts.loc[gid] >= self.min_count).sum())
            lines.append(
                f"  {sym} ({gid}): >= {self.min_count} counts in "
                f"{n_pass}/{counts.shape[1]} samples -> kept={bool(keep.loc[gid])}"
            )
        return lines

    def pca_sensitivity(self, logcpm: pd.DataFrame, meta: pd.DataFrame) -> None:
        score = pd.to_numeric(meta[config.SCORE_COL], errors="coerce")
        rows = []
        for k in (500, 1000, 2000, 5000, len(logcpm)):
            top_k = logcpm.var(axis=1).sort_values(ascending=False).index[:k]
            xk = logcpm.loc[top_k].T
            xk = xk - xk.mean(axis=0)
            model = PCA(n_components=3)
            pcs = pd.DataFrame(model.fit_transform(xk), index=xk.index, columns=["PC1", "PC2", "PC3"])
            var = model.explained_variance_ratio_
            rows.append({
                "n_top": k,
                "PC1_var": round(float(var[0]), 4),
                "PC2_var": round(float(var[1]), 4),
                "PC3_var": round(float(var[2]), 4),
                "spearman_PC1_score": round(float(pcs["PC1"].corr(score, method="spearman")), 3),
                "spearman_PC2_score": round(float(pcs["PC2"].corr(score, method="spearman")), 3),
            })
        pd.DataFrame(rows).to_csv(OUT / "pca_ntop_sensitivity.csv", index=False)

    def run_pca(self, logcpm: pd.DataFrame, meta: pd.DataFrame) -> None:
        top = logcpm.var(axis=1).sort_values(ascending=False).index[: self.n_top]
        x = logcpm.loc[top].T
        x = x - x.mean(axis=0)
        pca = PCA(n_components=10)
        names = [f"PC{i + 1}" for i in range(10)]
        pcs = pd.DataFrame(pca.fit_transform(x), index=x.index, columns=names)
        ratio = pca.explained_variance_ratio_

        pd.DataFrame({"component": names, "variance_explained": ratio}).to_csv(
            OUT / "pca_variance.csv", index=False
        )
        pcs.to_csv(OUT / "pca_scores.csv")

        variables = ["condition"] + config.TECHNICAL_VARS + config.BIOLOGICAL_VARS + config.PATHOLOGY_VARS
        for var in variables:
            if var not in meta.columns:
                continue
            safe = var.replace("char:", "").replace(" ", "_").replace(".", "_")
            self._scatter_by(
                pcs,
                meta[var],
                var,
                ratio,
                f"PCA of log2 CPM, top {self.n_top} variable genes, coloured by {var}",
                OUT / f"pca_by_{safe}.png",
            )

    @staticmethod
    def _scatter_by(pcs: pd.DataFrame, values: pd.Series, var: str, ratio, title: str, path) -> None:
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

        # Label extreme PC1 outliers (e.g. 01-0037, 32-0016, 32-0009).
        for sid in pcs.index[pcs["PC1"] > 80]:
            x_val, y_val = pcs.loc[sid, "PC1"], pcs.loc[sid, "PC2"]
            ax.annotate(
                str(sid),
                (x_val, y_val),
                xytext=(-5 if x_val > 100 else 4, 4),
                textcoords="offset points",
                ha="right" if x_val > 100 else "left",
                fontsize=7,
            )

        ax.set_xlabel(f"PC1 ({ratio[0]:.0%})")
        ax.set_ylabel(f"PC2 ({ratio[1]:.0%})")
        ax.set_title(title, fontsize=9)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def run(self) -> None:
        OUT.mkdir(parents=True, exist_ok=True)
        config.PROCESSED.mkdir(parents=True, exist_ok=True)
        counts, meta = self.load_counts()
        print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples")

        self.plot_library_sizes(counts, meta)
        filtered = self.filter_genes(counts)
        filtered.to_csv(config.PROCESSED / "counts_filtered.csv")
        meta.to_csv(config.PROCESSED / "metadata.csv")

        logcpm = np.log2(filtered / filtered.sum(axis=0) * 1e6 + 1)
        self.pca_sensitivity(logcpm, meta)
        self.run_pca(logcpm, meta)
        print("figures written to", OUT)


def main() -> None:
    QCExplorer().run()


if __name__ == "__main__":
    main()
