"""DUX4 target genes in the G3 and G4 contrasts, baseline vs best-matching design."""

from __future__ import annotations

import pandas as pd

import config
from step4_common import ALPHA, OUT


def best_method() -> str:
    """Top design of the overall ranking (common_genes), baseline if there is none."""
    path = OUT / "method_overall_ranking.csv"
    if not path.exists():
        return "baseline"
    overall = pd.read_csv(path)
    top = overall[(overall["pass"] == "common_genes") & (overall["overall_rank"] == 1)]
    return top["method"].iloc[0] if len(top) else "baseline"


def _targets_for_design(
    method: str, groups: tuple[str, ...]
) -> tuple[list[str], list[pd.DataFrame]]:
    """Count the DUX4 target genes that differ from controls, for one design."""
    targets = list(dict.fromkeys(g.split(".")[0] for g in config.DUX4_TARGET_GENES))
    folder = config.RESULTS / "step3_de"
    if method != "baseline":
        folder = folder / method

    lines, tables, hits = [], [], {}
    for group in groups:
        path = folder / f"de_{group}_vs_Control.csv"
        if not path.exists():
            lines.append(f"[targets {method}] {path.name} not found: {group} skipped")
            continue
        res = pd.read_csv(path, index_col=0)
        res.index = res.index.astype(str).str.split(".").str[0]
        res = res[~res.index.duplicated()]
        sub = res.reindex(targets)[["log2FoldChange", "padj"]]
        significant = sub["padj"] < ALPHA  # NaN padj counts as not significant
        up = significant & (sub["log2FoldChange"] > 0)
        down = significant & (sub["log2FoldChange"] < 0)
        hits[group] = set(sub.index[significant])
        lines.append(
            f"[targets {method} {group}] listed: {len(targets)}  "
            f"in results: {int(sub.index.isin(res.index).sum())}  "
            f"tested (padj not NaN): {int(sub['padj'].notna().sum())}  "
            f"differ (padj < {ALPHA}): {int(significant.sum())}  "
            f"up: {int(up.sum())}  down: {int(down.sum())}"
        )
        tables.append(sub.assign(design=method, group=group, significant=significant))
    if len(hits) == 2:
        a, b = groups
        lines.append(
            f"[targets {method}] differ in both {a} and {b}: {len(hits[a] & hits[b])}  "
            f"only {a}: {len(hits[a] - hits[b])}  only {b}: {len(hits[b] - hits[a])}"
        )
    return lines, tables


def compare_target_genes(groups: tuple[str, ...] = ("G3", "G4")) -> list[str]:
    """Target genes with the baseline and with the design closest to the paper."""
    best = best_method()
    lines = [f"[targets] design closest to the paper: {best}"]
    tables = []
    for method in dict.fromkeys(["baseline", best]):
        method_lines, method_tables = _targets_for_design(method, groups)
        lines += method_lines
        tables += method_tables
    if tables:
        pd.concat(tables).rename_axis("gene_id").to_csv(OUT / "dux4_targets_G3_G4.csv")
    return lines
