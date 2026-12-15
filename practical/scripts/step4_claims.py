"""Part B: join the paper's claimed genes with DE results."""

from __future__ import annotations

import numpy as np
import pandas as pd

from step4_common import ALPHA


def parse_paper_significance(claims: pd.DataFrame) -> tuple[pd.Series, int]:
    """Which claims were significant in the paper, and how many were assumed.

    Order of preference:
      1. the optional `padj_in_paper` column
      2. `padj=...` or `padj<...` in `notes`
      3. assumed significant, unless `notes` marks the gene as biomarker-only
    """
    notes = claims["notes"].fillna("").str.lower()
    found = notes.str.extract(r"padj\s*([=<])\s*([0-9]*\.?[0-9]+(?:e[+-]?[0-9]+)?)")
    operator = found[0]
    padj = pd.to_numeric(found[1], errors="coerce")

    if "padj_in_paper" in claims.columns:
        column = pd.to_numeric(claims["padj_in_paper"], errors="coerce")
        operator = operator.mask(column.notna(), "=")
        padj = column.fillna(padj)

    biomarker_only = notes.str.startswith("biomarker;") | notes.str.contains(
        "no de threshold"
    )
    # "padj<0.05" means significant, "padj=0.05" does not
    from_padj = (padj < ALPHA) | ((operator == "<") & (padj <= ALPHA))
    significant = pd.Series(
        np.where(padj.notna(), from_padj, ~biomarker_only), index=claims.index
    )
    n_assumed = int((padj.isna() & ~biomarker_only).sum())
    return significant.astype(bool), n_assumed


def compare_claims(
    res: pd.DataFrame, claims: pd.DataFrame, symbol_to_id: dict[str, str]
) -> pd.DataFrame:
    """One row per claimed gene with your log2FC, padj and direction check."""
    lookup = res.copy()
    lookup.index = lookup.index.to_series().astype(str).str.split(".").str[0]
    lookup = lookup[~lookup.index.duplicated()]

    rows = []
    for _, c in claims.iterrows():
        gene = str(c["gene"]).strip()
        g = symbol_to_id.get(gene, gene.split(".")[0])
        if g not in lookup.index:
            rows.append({**c.to_dict(), "found_in_my_results": False})
            continue

        h = lookup.loc[g]
        lfc = float(h["log2FoldChange"])
        my_dir = None if np.isnan(lfc) else ("up" if lfc > 0 else "down")
        paper_dir = str(c.get("direction_in_paper", "")).strip().lower()
        comparable = my_dir is not None and paper_dir in ("up", "down")
        rows.append(
            {
                **c.to_dict(),
                "found_in_my_results": True,
                "my_log2FC": round(lfc, 3),
                "my_padj": h["padj"],
                "my_significant": bool(h["padj"] < ALPHA),
                "my_direction": my_dir,
                # empty when the paper gives no direction
                "direction_agrees": my_dir == paper_dir if comparable else None,
            }
        )
    return pd.DataFrame(rows)
