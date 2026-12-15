"""Agreement metrics between one DE table and the paper's claims."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def lins_ccc(x, y) -> float:
    """Lin's concordance correlation: agreement with the y = x line."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    cov = np.mean((x - x.mean()) * (y - y.mean()))
    denom = x.var() + y.var() + (x.mean() - y.mean()) ** 2
    return float(2 * cov / denom) if denom > 0 else np.nan


def alignment_metrics(
    df: pd.DataFrame, method: str, contrast: str, eval_pass: str
) -> dict:
    """Overlap, direction agreement, correlation and fold-change error."""
    n_paper_sig = int(df["paper_significant"].sum())

    found = df[df["found_in_my_results"].astype(bool)].copy()
    for col in ["my_log2FC", "my_significant", "direction_agrees", "value_in_paper"]:
        if col not in found.columns:
            found[col] = np.nan

    my_sig = found["my_significant"].eq(True)
    # a gene significant in the opposite direction is not a hit
    hit = (
        found["paper_significant"].astype(bool)
        & my_sig
        & ~found["direction_agrees"].eq(False)
    )
    direction = found["direction_agrees"].dropna().astype(float)

    found["paper_val"] = pd.to_numeric(found["value_in_paper"], errors="coerce")
    numeric = found.dropna(subset=["paper_val", "my_log2FC"])
    r_pearson = r_spearman = ccc = rmse = mae = np.nan
    if len(numeric) >= 3:
        x = numeric["paper_val"].astype(float)
        y = numeric["my_log2FC"].astype(float)
        r_pearson = pearsonr(x, y)[0]
        r_spearman = spearmanr(x, y)[0]
        ccc = lins_ccc(x, y)
        rmse = float(np.sqrt(np.mean((y - x) ** 2)))
        mae = float(np.mean(np.abs(y - x)))

    return {
        "pass": eval_pass,
        "contrast": contrast,
        "method": method,
        "paper_claims_total": len(df),
        "paper_n_sig": n_paper_sig,
        "found_in_method": len(found),
        "my_n_sig": int(my_sig.sum()),
        "both_sig": int(hit.sum()),
        "sig_recall": hit.sum() / n_paper_sig if n_paper_sig else np.nan,
        "direction_agree_pct": 100 * direction.mean() if len(direction) else np.nan,
        "n_numeric_compared": len(numeric),
        "ccc": ccc,
        "pearson_r": r_pearson,
        "spearman_r": r_spearman,
        "log2fc_rmse": rmse,
        "log2fc_mae": mae,
    }
