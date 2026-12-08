"""Biomarker score in Normal MRI vs STIR+ MRI biopsies."""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

NORMAL = "Normal MRI"
STIR_POS = "STIR+ MRI (>0)"
ORDER = [STIR_POS, NORMAL]
PALETTE = {NORMAL: "#66c2a5", STIR_POS: "#fc8d62"}


def _assign_groups(
    scores: pd.Series, meta: pd.DataFrame, stir_col: str
) -> pd.DataFrame:
    """Align scores with metadata and label each sample by STIR status."""
    df = (
        pd.DataFrame({"score": scores}).join(meta, how="inner").dropna(subset=["score"])
    )
    stir = pd.to_numeric(df[stir_col], errors="coerce")
    df["group"] = np.where(stir.isna(), None, np.where(stir > 0, STIR_POS, NORMAL))
    return df.dropna(subset=["group"])


def _group_stats(df: pd.DataFrame) -> list[str]:
    n_total = len(df)
    out = ["\n========== STIR MRI STATISTICS =========="]
    for name in [NORMAL, STIR_POS]:
        values = df.loc[df["group"] == name, "score"]
        percentage = 100 * len(values) / n_total if n_total else 0
        out.extend(
            [
                f"\n{name}",
                f"Samples: {len(values)}/{n_total} ({percentage:.1f}%)",
                f"Mean ± SD: {values.mean():.2f} ± {values.std():.2f}",
                f"Median [IQR]: {values.median():.2f} "
                f"[{values.quantile(0.25):.2f}–{values.quantile(0.75):.2f}]",
            ]
        )
    return out


def _mann_whitney(df: pd.DataFrame) -> tuple[float, list[str]]:
    """Compute the test and effect size, returning (p-value, summary lines)."""
    neg = df.loc[df["group"] == NORMAL, "score"]
    pos = df.loc[df["group"] == STIR_POS, "score"]
    if neg.empty or pos.empty:
        return np.nan, ["\nMann-Whitney test not possible: one group is empty."]

    result = mannwhitneyu(pos, neg, alternative="two-sided")
    effect_size = 2 * result.statistic / (len(pos) * len(neg)) - 1
    out = [
        "\nMann-Whitney U test",
        f"U statistic: {result.statistic:.2f}",
        f"P-value: {result.pvalue:.5g}",
        f"Rank-biserial correlation: {effect_size:.3f}",
    ]
    return result.pvalue, out


def _cluster_counts(df: pd.DataFrame, cluster_col: str) -> list[str]:
    clusters = pd.to_numeric(df[cluster_col], errors="coerce")
    stir = df.loc[(df["group"] == STIR_POS) & clusters.notna()].copy()
    stir["cluster"] = clusters.loc[stir.index]
    n_2_4 = stir["cluster"].isin([2, 3, 4]).sum()

    out = [
        "\nSTIR+ MRI samples by cluster",
        f"STIR+ samples with known cluster: {len(stir)}",
        f"STIR+ samples in clusters 2-4: {n_2_4}",
    ]
    if len(stir) > 0:
        out.append(f"Percentage in clusters 2-4: {100 * n_2_4 / len(stir):.1f}%")
    out.extend(
        [
            "\nIndividual cluster counts:",
            stir["cluster"].value_counts().sort_index().to_string(),
        ]
    )
    return out


def _draw(df: pd.DataFrame, p_val: float) -> tuple[plt.Figure, plt.Axes]:
    fig, ax = plt.subplots(figsize=(6.5, 5), dpi=150)
    sns.boxplot(
        data=df,
        x="group",
        y="score",
        order=ORDER,
        hue="group",
        palette=PALETTE,
        legend=False,
        width=0.45,
        fliersize=0,
        boxprops={"alpha": 0.75},
        ax=ax,
    )
    sns.stripplot(
        data=df,
        x="group",
        y="score",
        order=ORDER,
        color="#222222",
        size=6,
        jitter=0.15,
        alpha=0.85,
        ax=ax,
    )

    n = df["group"].value_counts()
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([f"{g}\n(n={n.get(g, 0)})" for g in ORDER])

    y_max = df["score"].max()
    y_span = y_max - df["score"].min()
    if y_span == 0:
        y_span = max(abs(y_max) * 0.1, 1)
    y_bar = y_max + 0.08 * y_span
    h = 0.03 * y_span
    ax.plot([0, 0, 1, 1], [y_bar, y_bar + h, y_bar + h, y_bar], lw=1.3, c="black")

    p_text = (
        f"Mann-Whitney p = {p_val:.4g}" if pd.notna(p_val) else "Mann-Whitney p = NA"
    )
    ax.text(
        0.5,
        y_bar + h + 0.01 * y_span,
        p_text,
        ha="center",
        va="bottom",
        fontsize=10,
        fontweight="bold",
    )
    ax.set_ylim(top=y_bar + 0.14 * y_span)
    ax.set_xlabel("")
    ax.set_ylabel("FSHD Biomarker Score (VST log2 diff)")
    ax.set_title("Biomarker Score by Muscle STIR Status")
    sns.despine(ax=ax)
    plt.tight_layout()
    return fig, ax


def plot_stir_comparison(
    scores: pd.Series,
    meta: pd.DataFrame,
    stir_col: str = "STIR",
    cluster_col: str | None = None,
    save_path: str | Path | None = None,
    text: list[str] | None = None,
) -> tuple[plt.Figure, plt.Axes]:
    """Compare FSHD biomarker scores between Normal MRI and STIR+ MRI."""
    df = _assign_groups(scores, meta, stir_col)

    stir_lines = _group_stats(df)
    p_val, mw_lines = _mann_whitney(df)
    stir_lines.extend(mw_lines)

    if cluster_col is not None:
        stir_lines.extend(_cluster_counts(df, cluster_col))

    if text is not None:
        text.extend(stir_lines)

    fig, ax = _draw(df, p_val)
    if save_path:
        fig.savefig(save_path, bbox_inches="tight")
    return fig, ax
