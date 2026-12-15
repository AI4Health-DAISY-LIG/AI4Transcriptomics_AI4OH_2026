"""Rank the baseline and sensitivity DE designs by agreement with the paper."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

import config
from step4_claims import compare_claims, parse_paper_significance
from step4_common import OUT
from step4_metrics import alignment_metrics


def _method_dirs() -> dict[str, Path]:
    """Baseline folder plus every sensitivity run."""
    dirs = {"baseline": config.RESULTS / "step3_de"}
    sens_root = config.RESULTS / "step3_de" / "sensitivity"
    if sens_root.exists():
        for sub in sorted(sens_root.iterdir()):
            if sub.is_dir():
                dirs[f"sensitivity/{sub.name}"] = sub
    return dirs


def _claim_tables(
    claims: pd.DataFrame, symbol_to_id: dict[str, str]
) -> dict[tuple[str, str], pd.DataFrame]:
    """Join claims with each (contrast, method) DE file."""
    tables = {}
    for method, folder in _method_dirs().items():
        for de_file in sorted(folder.glob("de_*.csv")):
            contrast = de_file.stem.removeprefix("de_")
            mine = claims[
                claims["my_contrast"].fillna("").str.strip().isin(["", contrast])
            ]
            if mine.empty:
                continue
            table = compare_claims(
                pd.read_csv(de_file, index_col=0), mine, symbol_to_id
            )
            tables[(contrast, method)] = table
            if method == "baseline":
                table.to_csv(OUT / f"claims_vs_results_{contrast}.csv", index=False)
    return tables


def _metrics_table(tables: dict[tuple[str, str], pd.DataFrame]) -> pd.DataFrame:
    """Metrics for all available genes and for genes common to all methods."""
    rows = []
    for contrast in sorted({c for c, _ in tables}):
        by_method = {m: t for (c, m), t in tables.items() if c == contrast}
        common = set.intersection(
            *(
                set(t.loc[t["found_in_my_results"], "_gene_key"])
                for t in by_method.values()
            )
        )
        for method, t in by_method.items():
            rows.append(alignment_metrics(t, method, contrast, "all_available"))
            rows.append(
                alignment_metrics(
                    t[t["_gene_key"].isin(common)], method, contrast, "common_genes"
                )
            )
    return pd.DataFrame(rows)


def _rank_within_contrast(metrics: pd.DataFrame) -> pd.DataFrame:
    ranked = metrics.copy()
    # no score if any of the three parts is missing
    ranked["closeness_score"] = (
        ranked[["ccc", "sig_recall"]]
        .assign(dir_frac=ranked["direction_agree_pct"] / 100)
        .mean(axis=1, skipna=False)
        .round(4)
    )
    ranked["rank"] = (
        ranked.groupby(["pass", "contrast"])["closeness_score"]
        .rank(ascending=False, method="min")
        .astype("Int64")
    )
    return ranked.sort_values(["pass", "contrast", "rank", "log2fc_rmse"]).round(4)


def _overall_ranking(ranked: pd.DataFrame) -> pd.DataFrame:
    """Average only over contrasts where every method has a score."""
    scored = ranked.dropna(subset=["closeness_score"])
    n_here = scored.groupby(["pass", "contrast"])["method"].transform("nunique")
    n_all = scored.groupby("pass")["method"].transform("nunique")
    shared = scored[n_here == n_all]

    overall = (
        shared.groupby(["pass", "method"], as_index=False)
        .agg(
            contrasts_evaluated=("contrast", "count"),
            mean_closeness=("closeness_score", "mean"),
            mean_rank=("rank", "mean"),
            mean_ccc=("ccc", "mean"),
            mean_recall=("sig_recall", "mean"),
            mean_rmse=("log2fc_rmse", "mean"),
        )
        .round(4)
        .sort_values(["pass", "mean_closeness"], ascending=[True, False])
    )
    overall["overall_rank"] = (
        overall.groupby("pass")["mean_closeness"]
        .rank(ascending=False, method="min")
        .astype("Int64")
    )
    return overall


def _summary_lines(ranked: pd.DataFrame, overall: pd.DataFrame) -> list[str]:
    lines = [
        "[claims] Rankings saved to method_comparison_ranked.csv "
        "and method_overall_ranking.csv"
    ]
    for (eval_pass, contrast), grp in ranked.groupby(["pass", "contrast"]):
        best = grp[grp["rank"].eq(1).fillna(False)]
        if best.empty:
            lines.append(f"  [{eval_pass} | {contrast}] not ranked: missing metrics")
            continue
        top = best.iloc[0]
        lines.append(
            f"  [{eval_pass} | {contrast}] best={', '.join(best['method'])} "
            f"(closeness={top['closeness_score']}, ccc={top['ccc']}, "
            f"recall={top['sig_recall']}, RMSE={top['log2fc_rmse']})"
        )

    lines.append("[claims] Overall leaderboard (common_genes):")
    for _, row in overall[overall["pass"] == "common_genes"].iterrows():
        lines.append(
            f"  #{row['overall_rank']} {row['method']}: "
            f"closeness={row['mean_closeness']:.4f}, "
            f"contrasts={row['contrasts_evaluated']}, "
            f"ccc={row['mean_ccc']:.4f}, recall={row['mean_recall']:.4f}"
        )
    return lines


def evaluate_de_methods(
    claims: pd.DataFrame, symbol_to_id: dict[str, str]
) -> tuple[pd.DataFrame, list[str]]:
    """Compare baseline and sensitivity DE methods against paper_claims.csv."""
    claims = claims.copy()
    claims["paper_significant"], n_assumed = parse_paper_significance(claims)
    claims["_gene_key"] = (
        claims["gene"].str.strip().map(lambda g: symbol_to_id.get(g, g.split(".")[0]))
    )

    tables = _claim_tables(claims, symbol_to_id)
    if not tables:
        return pd.DataFrame(), ["[claims] No matching DE files found to evaluate."]

    ranked = _rank_within_contrast(_metrics_table(tables))
    ranked.to_csv(OUT / "method_comparison_ranked.csv", index=False)
    overall = _overall_ranking(ranked)
    overall.to_csv(OUT / "method_overall_ranking.csv", index=False)

    lines = _summary_lines(ranked, overall)
    n_blank = int((claims["my_contrast"].fillna("").str.strip() == "").sum())
    if n_blank:
        lines.append(
            f"[warning] {n_blank} claims have no my_contrast: used in every contrast"
        )
    if n_assumed:
        lines.append(f"[warning] {n_assumed} claims have no padj: assumed significant")
    return ranked, lines
