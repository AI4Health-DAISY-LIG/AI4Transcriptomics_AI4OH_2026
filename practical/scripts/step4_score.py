"""Part A: the biomarker score and its comparison with the deposited one."""

from __future__ import annotations

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402
from step4_common import OUT  # noqa: E402
from step4_fshd_clustering import biomarker_vst  # noqa: E402


def biomarker_score(
    counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame
) -> pd.Series:
    """Reproduction of the paper's FSHD score, one value per sample of `counts`.

    counts      raw counts, genes (GENCODE ids) x samples
    meta        one row per sample, with `condition`
    gene_names  gene_id, gene_id_noversion, gene_name, gene_type

    Sum over the biomarker genes of (VST value - mean of the non-outlier controls).
    """
    values = biomarker_vst(counts, meta, gene_names)
    is_control = meta["condition"].str.lower().str.contains("control")
    controls = [s for s in meta.index[is_control] if s not in config.OUTLIERS]
    return values.sub(values[controls].mean(axis=1), axis=0).sum(axis=0)


def compare_score(score: pd.Series, meta: pd.DataFrame) -> list[str]:
    table = pd.DataFrame(
        {
            "my_score": score,
            "condition": meta["condition"],
            "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
            "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
        }
    )
    table.to_csv(OUT / "biomarker_score.csv")

    rows = []
    for var in [config.SCORE_COL] + [
        v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL
    ]:
        other = pd.to_numeric(meta[var], errors="coerce")
        both = score.notna() & other.notna()
        rows.append(
            {
                "variable": var.replace("char:", ""),
                "n": int(both.sum()),
                "spearman": round(score[both].corr(other[both], method="spearman"), 3),
            }
        )
    corr = pd.DataFrame(rows)
    corr.to_csv(OUT / "score_correlations.csv", index=False)

    fig, ax = plt.subplots(figsize=(5, 5))
    for group, part in table.dropna(subset=["deposited_score"]).groupby(
        "deposited_group"
    ):
        ax.scatter(
            part["deposited_score"], part["my_score"], s=30, label=f"group {int(group)}"
        )

    ax.axline((0, 0), slope=1, color="blue", linestyle="--", label="y = x")
    ax.set_xlabel("score deposited on GEO (rnaseq.score)")
    ax.set_ylabel("my score")
    ax.legend(fontsize=7, title="authors' group")
    fig.tight_layout()
    fig.savefig(OUT / "score_mine_vs_deposited.png", dpi=150)
    plt.close(fig)

    by_group = table.groupby(table["deposited_group"].fillna(0).astype(int))["my_score"]
    return [
        "[score] Spearman of my score with the deposited variables:",
        corr.to_string(index=False),
        "[score] my score by authors' group (0 = control): min, median, max",
        by_group.agg(["count", "min", "median", "max"]).round(2).to_string(),
    ]
