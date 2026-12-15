"""Step 4: biomarker score, paper-claim verification, and reproducibility scorecard."""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import config
import matplotlib.pyplot as plt

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05


class BiomarkerScorer:
    """Computes the four-gene DUX4 score and compares it with GEO and MRI variables."""

    @staticmethod
    def _deseq2_size_factors(counts: pd.DataFrame) -> pd.Series:
        pos = counts[(counts > 0).all(axis=1)]
        log_geo = np.log(pos).mean(axis=1)
        return np.exp(np.log(pos).sub(log_geo, axis=0).median(axis=0))

    def score(self, counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame) -> pd.Series:
        # Substitute for R DESeq2 rlog: median-of-ratios log2(norm + 1) minus control mean.
        sym_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id"]))
        bm_ids = [sym_to_id[sym] for sym in config.BIOMARKERS]
        norm_bm = counts.loc[bm_ids].div(self._deseq2_size_factors(counts), axis=1)
        log2_bm = np.log2(norm_bm + 1.0)
        ctrl_mask = meta.loc[counts.columns, "condition"] == config.REFERENCE_LEVEL
        result = log2_bm.sub(log2_bm.loc[:, ctrl_mask].mean(axis=1), axis=0).sum(axis=0)
        result.name = "my_score"
        return result

    def compare_with_geo(self, score: pd.Series, meta: pd.DataFrame) -> tuple[list[str], dict[str, float]]:
        table = pd.DataFrame({
            "my_score": score,
            "condition": meta["condition"],
            "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
            "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
        })
        table.to_csv(OUT / "biomarker_score.csv")

        corr = self._score_correlations(score, meta)
        mri_summary, stir_pos = self._mri_comparison(score, table, meta)
        r_dep = float(corr.loc[corr["variable"] == "rnaseq.score", "spearman"].iloc[0])
        self._plot_score_scatter(table, r_dep)

        agg = table.groupby(table["deposited_group"].fillna(0).astype(int))["my_score"].agg(
            ["count", "min", "median", "max"]
        ).round(2)
        fshd_agg = agg.loc[[1, 2, 3, 4]]
        monotonic_pairs = sum(
            float(fshd_agg.loc[g, "max"]) < float(fshd_agg.loc[g + 1, "min"]) for g in (1, 2, 3)
        )

        metrics = {
            "score_spearman_vs_geo": r_dep,
            "group_boundary_separation": monotonic_pairs / 3.0,
            "stir_pos_groups2to4_frac": float((table.loc[stir_pos, "deposited_group"] >= 2).mean()),
        }
        lines = [
            "[score] Spearman of my score with the deposited variables:",
            corr.to_string(index=False),
            "[score] my score by authors' group (0 = control): min, median, max",
            agg.to_string(),
            "[score] MRI-normal vs STIR+ summary:",
            mri_summary.to_string(index=False),
        ]
        return lines, metrics

    @staticmethod
    def _score_correlations(score: pd.Series, meta: pd.DataFrame) -> pd.DataFrame:
        corr_vars = [config.SCORE_COL] + [v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL]
        rows = []
        for var in corr_vars:
            other = pd.to_numeric(meta[var], errors="coerce")
            both = score.notna() & other.notna()
            res = stats.spearmanr(score[both], other[both])
            rows.append({
                "variable": var.replace("char:", ""),
                "n": int(both.sum()),
                "spearman": round(float(res.statistic), 4),
                "pvalue": float(res.pvalue),
            })
        corr = pd.DataFrame(rows)
        corr["pvalue_bonferroni_7vars"] = (corr["pvalue"] * (len(corr) - 1)).clip(upper=1.0)
        corr.to_csv(OUT / "score_correlations.csv", index=False)
        return corr

    @staticmethod
    def _mri_comparison(
        score: pd.Series, table: pd.DataFrame, meta: pd.DataFrame
    ) -> tuple[pd.DataFrame, pd.Series]:
        fshd = meta["condition"] == "FSHD"
        stir = pd.to_numeric(meta["char:stir"], errors="coerce")
        t1 = pd.to_numeric(meta["char:t1"], errors="coerce")
        mri_norm = fshd & (stir == 0) & (t1 == 0)
        stir_pos = fshd & (stir > 0)

        u_p = float(stats.mannwhitneyu(score[stir_pos], score[mri_norm], alternative="two-sided").pvalue)
        t_p = float(stats.ttest_ind(score[stir_pos], score[mri_norm], equal_var=False).pvalue)

        rows = []
        for label, mask in (("MRI_normal (STIR=0 & T1=0)", mri_norm), ("STIR_positive (STIR>0)", stir_pos)):
            rows.append({
                "subset": label,
                "n": int(mask.sum()),
                "my_score_mean": round(float(score[mask].mean()), 3),
                "my_score_sd": round(float(score[mask].std()), 3),
                "deposited_score_mean": round(float(table.loc[mask, "deposited_score"].mean()), 3),
                "deposited_score_sd": round(float(table.loc[mask, "deposited_score"].std()), 3),
                "mannwhitney_p": u_p,
                "welch_t_p": t_p,
            })
        mri_summary = pd.DataFrame(rows)
        mri_summary.to_csv(OUT / "score_mri_summary.csv", index=False)
        return mri_summary, stir_pos

    @staticmethod
    def _plot_score_scatter(table: pd.DataFrame, r_dep: float) -> None:
        fig, ax = plt.subplots(figsize=(5.5, 5))
        for group, part in table.dropna(subset=["deposited_score"]).groupby("deposited_group"):
            ax.scatter(part["deposited_score"], part["my_score"], s=35, label=f"group {int(group)}")
        ax.set_xlabel("score deposited on GEO (rnaseq.score, DESeq2 rlog)")
        ax.set_ylabel("my score (DESeq2 size-factor log2(x+1))")
        ax.set_title(f"Recomputed vs deposited 4-gene score (Spearman r = {r_dep:.4f})", fontsize=9)
        ax.legend(fontsize=8, title="authors' group")
        fig.tight_layout()
        fig.savefig(OUT / "score_mine_vs_deposited.png", dpi=150)
        plt.close(fig)


class PaperComparison:
    """Checks DE results against curated paper claims and builds the reproducibility scorecard."""

    def __init__(self, alpha: float = ALPHA) -> None:
        self.alpha = alpha
        self.scorer = BiomarkerScorer()

    def compare_claims(
        self, res: pd.DataFrame, claims: pd.DataFrame, symbol_to_id: dict[str, str]
    ) -> pd.DataFrame:
        lookup = res.copy()
        lookup.index = lookup.index.to_series().astype(str).str.split(".").str[0]
        lookup = lookup[~lookup.index.duplicated()]

        rows = []
        for _, claim in claims.iterrows():
            gene = str(claim["gene"]).strip()
            gid = symbol_to_id.get(gene, gene.split(".")[0])
            if gid not in lookup.index:
                rows.append({**claim.to_dict(), "found_in_my_results": False})
                continue
            hit = lookup.loc[gid]
            my_dir = "up" if hit["log2FoldChange"] > 0 else "down"
            rows.append({
                **claim.to_dict(),
                "found_in_my_results": True,
                "my_log2FC": round(float(hit["log2FoldChange"]), 3),
                "my_padj": hit["padj"],
                "my_significant": bool(hit["padj"] < self.alpha) if pd.notna(hit["padj"]) else False,
                "my_direction": my_dir,
                "direction_agrees": my_dir == str(claim.get("direction_in_paper", "")).strip().lower(),
            })
        return pd.DataFrame(rows)

    def compute_reproducibility_metrics(
        self,
        meta: pd.DataFrame,
        score_metrics: dict[str, float],
        claim_tables: dict[str, pd.DataFrame],
    ) -> tuple[pd.DataFrame, list[str]]:
        char_cols = [c for c in meta.columns if c.startswith("char:")]
        ctrl_comp = float(meta.loc[meta["condition"] == config.REFERENCE_LEVEL, char_cols].notna().mean().mean())
        fshd_comp = float(meta.loc[meta["condition"] != config.REFERENCE_LEVEL, char_cols].notna().mean().mean())

        rows = [
            {
                "metric": "geo_metadata_completeness_controls",
                "value": round(ctrl_comp, 4),
                "scale": "0 to 1",
                "notes": f"Fraction of non-missing char:* entries across {len(char_cols)} GEO fields in Controls (vs {fshd_comp:.3f} in FSHD)",
            },
            {
                "metric": "geo_metadata_completeness_fshd",
                "value": round(fshd_comp, 4),
                "scale": "0 to 1",
                "notes": f"Fraction of non-missing char:* entries across {len(char_cols)} GEO fields in FSHD",
            },
            {
                "metric": "biomarker_score_spearman_vs_geo",
                "value": round(score_metrics["score_spearman_vs_geo"], 4),
                "scale": "-1 to 1",
                "notes": "Spearman correlation between recomputed DESeq2-norm log2(x+1) score and GEO rnaseq.score (n=34 FSHD)",
            },
            {
                "metric": "biomarker_group_boundary_separation",
                "value": round(score_metrics["group_boundary_separation"], 4),
                "scale": "0 to 1",
                "notes": "Fraction of adjacent group boundaries (G1<G2, G2<G3, G3<G4) with zero score overlap",
            },
        ]

        comp_path = config.RESULTS / "step3_de" / "design_comparison.csv"
        if comp_path.exists():
            for _, r in pd.read_csv(comp_path).iterrows():
                rows.append({
                    "metric": f"design_jaccard_{r['contrast']}",
                    "value": round(float(r["jaccard"]), 4),
                    "scale": "0 to 1",
                    "notes": f"Jaccard overlap of padj<0.05 genes between ~factor and ~batch+factor (LFC Spearman={r['lfc_spearman']:.3f})",
                })

        for tag, tbl in claim_tables.items():
            found = tbl[tbl["found_in_my_results"]]
            if found.empty:
                continue
            n_dir = int(found["direction_agrees"].sum())
            n_both = int((found["direction_agrees"] & found["my_significant"]).sum())
            rows.extend([
                {
                    "metric": f"claims_direction_agreement_{tag}",
                    "value": round(n_dir / len(found), 4),
                    "scale": "0 to 1",
                    "notes": f"{n_dir}/{len(found)} claimed genes match direction in {tag}",
                },
                {
                    "metric": f"claims_sig_and_direction_{tag}",
                    "value": round(n_both / len(found), 4),
                    "scale": "0 to 1",
                    "notes": f"{n_both}/{len(found)} claimed genes are padj<{self.alpha} with matching direction in {tag}",
                },
            ])

        df = pd.DataFrame(rows)
        df.to_csv(OUT / "reproducibility_metrics.csv", index=False)
        return df, ["", "[reproducibility] Coded reproducibility scorecard:", df.to_string(index=False)]

    def run(self) -> None:
        OUT.mkdir(parents=True, exist_ok=True)
        gene_names = pd.read_csv(config.GENE_NAMES)
        meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
        counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]

        # Part A: biomarker score and MRI/pathology comparison.
        score = self.scorer.score(counts, meta, gene_names)
        score_lines, score_metrics = self.scorer.compare_with_geo(score.reindex(meta.index), meta)
        summary = score_lines + [""]

        # Part B: match curated paper claims against Step 3 DE tables.
        claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
        claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
        symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
        claim_tables: dict[str, pd.DataFrame] = {}

        for de_file in sorted((config.RESULTS / "step3_de").glob("de_*.csv")) if not claims.empty else []:
            tag = de_file.stem.removeprefix("de_")
            subset = claims[claims["my_contrast"].fillna("").str.strip().isin(["", tag])]
            if subset.empty:
                continue
            table = self.compare_claims(pd.read_csv(de_file, index_col=0), subset, symbol_to_id)
            table.to_csv(OUT / f"claims_vs_results_{tag}.csv", index=False)
            claim_tables[tag] = table

            found = table[table["found_in_my_results"]]
            n_sig = int(found["my_significant"].sum())
            n_dir = int(found["direction_agrees"].sum())
            n_both = int((found["my_significant"] & found["direction_agrees"]).sum())
            summary.append(
                f"[{tag}] claimed genes: {len(table)}  found in my results: {len(found)}  "
                f"sig (padj<{self.alpha}): {n_sig}  same direction: {n_dir}  sig+same direction: {n_both}"
            )

        # Part C: automated reproducibility scorecard.
        _, repro_lines = self.compute_reproducibility_metrics(meta, score_metrics, claim_tables)
        summary += repro_lines

        (OUT / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print("\n".join(summary))


def main() -> None:
    PaperComparison().run()


if __name__ == "__main__":
    main()
