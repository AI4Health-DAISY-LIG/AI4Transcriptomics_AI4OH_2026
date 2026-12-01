"""Step 4: compare your analysis with what the paper reports.

Part A, the biomarker score. The paper scores each biopsy from four DUX4 target genes
and deposits that score and the resulting group on GEO. You write `biomarker_score`
from the paper's Methods; the script then compares your score with the deposited one
and with the MRI and pathology variables.

Part B, the claims. You fill paper/paper_claims.csv; the script joins each claimed gene
with your differential expression results.

Inputs:
  data/raw/<counts>, data/processed/metadata.csv, data/processed/gene_names.csv
  results/step3_de/de_*.csv, paper/paper_claims.csv
Outputs (results/step4_comparison/):
  biomarker_score.csv                 your score next to the authors' score and group
  score_mine_vs_deposited.png
  score_correlations.csv              Spearman of your score with the deposited variables
  claims_vs_results_<contrast>.csv    each claimed gene with your padj, log2FC, direction check
  dux4_targets_G3_G4.csv              DUX4 target genes in the G3 and G4 contrasts
  summary.txt

Run:  uv run python scripts/step4_compare_with_paper.py
"""

from __future__ import annotations

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
import config  # noqa: E402
from pydeseq2.dds import DeseqDataSet
import seaborn as sns
from scipy.stats import mannwhitneyu
from step4_fshd_clustering import biomarker_vst, compare_clusters

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05


def biomarker_score(
    counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame
) -> pd.Series | None:
    """Your reproduction of the paper's FSHD score, one value per sample of `counts`.

    counts      raw counts, genes (GENCODE ids) x samples
    meta        one row per sample, with `condition`
    gene_names  gene_id, gene_id_noversion, gene_name, gene_type

    TODO(student): read "RNA-Seq analysis" in the paper's Methods and implement the score
    for config.BIOMARKERS. The paper names a DESeq2 transformation that PyDESeq2 does not
    have: choose a substitute, and state it in worksheets/step4_comparison.md. Return a Series
    indexed like counts.columns.
    """
    values = biomarker_vst(counts, meta, gene_names)
    is_control = meta["condition"].str.lower().str.contains("control")
    controls = [s for s in meta.index[is_control] if s not in config.OUTLIERS]
    return values.sub(values[controls].mean(axis=1), axis=0).sum(axis=0)


def plot_stir_comparison(
    scores: pd.Series,
    meta: pd.DataFrame,
    stir_col: str = "STIR",
    condition_col: str = "condition",
    cluster_col: str | None = None,
    save_path: str | None = None,
) -> tuple[plt.Figure, plt.Axes]:
    """Compare FSHD biomarker scores between Normal MRI and STIR+ MRI."""

    # Align scores and metadata
    df = (
        pd.DataFrame({"score": scores}).join(meta, how="inner").dropna(subset=["score"])
    )

    # Assign MRI groups
    stir_values = pd.to_numeric(df[stir_col], errors="coerce")

    df["group"] = np.where(
        stir_values.isna(),
        None,
        np.where(stir_values > 0, "STIR+ MRI (>0)", "Normal MRI"),
    )

    df = df.dropna(subset=["group"])

    order = ["STIR+ MRI (>0)", "Normal MRI"]

    neg_scores = df.loc[df["group"] == "Normal MRI", "score"]
    pos_scores = df.loc[df["group"] == "STIR+ MRI (>0)", "score"]

    n_total = len(df)

    def describe_group(values: pd.Series) -> dict:
        return {
            "n": len(values),
            "percentage": 100 * len(values) / n_total if n_total else 0,
            "mean": values.mean(),
            "std": values.std(),
            "median": values.median(),
            "q1": values.quantile(0.25),
            "q3": values.quantile(0.75),
        }

    normal_stats = describe_group(neg_scores)
    stir_stats = describe_group(pos_scores)

    print("\n========== STIR MRI STATISTICS ==========")

    for name, stats in [
        ("Normal MRI", normal_stats),
        ("STIR+ MRI (>0)", stir_stats),
    ]:
        print(f"\n{name}")
        print(f"Samples: {stats['n']}/{n_total} " f"({stats['percentage']:.1f}%)")
        print(f"Mean ± SD: {stats['mean']:.2f} ± {stats['std']:.2f}")
        print(
            f"Median [IQR]: {stats['median']:.2f} "
            f"[{stats['q1']:.2f}–{stats['q3']:.2f}]"
        )

    if len(neg_scores) > 0 and len(pos_scores) > 0:
        mw_result = mannwhitneyu(
            pos_scores,
            neg_scores,
            alternative="two-sided",
        )

        u_stat = mw_result.statistic
        p_val = mw_result.pvalue

        print("\nMann-Whitney U test")
        print(f"U statistic: {u_stat:.2f}")
        print(f"P-value: {p_val:.5g}")

        # Rank-biserial correlation (effect size)
        effect_size = 2 * u_stat / (len(pos_scores) * len(neg_scores)) - 1

        print(f"Rank-biserial correlation: {effect_size:.3f}")

    else:
        u_stat = np.nan
        p_val = np.nan
        effect_size = np.nan

        print("\nMann-Whitney test not possible: one group is empty.")

    if cluster_col is not None:

        clusters = pd.to_numeric(df[cluster_col], errors="coerce")

        stir_clustered = df.loc[
            (df["group"] == "STIR+ MRI (>0)") & clusters.notna()
        ].copy()

        stir_clustered["cluster"] = clusters.loc[stir_clustered.index]

        n_stir_clustered = len(stir_clustered)

        n_stir_2_4 = stir_clustered["cluster"].isin([2, 3, 4]).sum()

        print("\nSTIR+ MRI samples by cluster")
        print(f"STIR+ samples with known cluster: {n_stir_clustered}")
        print(f"STIR+ samples in clusters 2-4: {n_stir_2_4}")

        if n_stir_clustered > 0:
            print(
                f"Percentage in clusters 2-4: "
                f"{100 * n_stir_2_4 / n_stir_clustered:.1f}%"
            )

        print("\nIndividual cluster counts:")
        print(stir_clustered["cluster"].value_counts().sort_index())

    fig, ax = plt.subplots(figsize=(6.5, 5), dpi=150)

    palette = {
        "Normal MRI": "#66c2a5",
        "STIR+ MRI (>0)": "#fc8d62",
    }

    sns.boxplot(
        data=df,
        x="group",
        y="score",
        order=order,
        palette=palette,
        width=0.45,
        fliersize=0,
        boxprops={"alpha": 0.75},
        ax=ax,
    )

    sns.stripplot(
        data=df,
        x="group",
        y="score",
        order=order,
        color="#222222",
        size=6,
        jitter=0.15,
        alpha=0.85,
        ax=ax,
    )

    # Sample counts on x-axis
    counts_by_group = df["group"].value_counts()

    ax.set_xticklabels([f"{g}\n(n={counts_by_group.get(g, 0)})" for g in order])

    # P-value annotation
    y_min = df["score"].min()
    y_max = df["score"].max()
    y_span = y_max - y_min

    if y_span == 0:
        y_span = max(abs(y_max) * 0.1, 1)

    y_bar = y_max + 0.08 * y_span
    h = 0.03 * y_span

    ax.plot(
        [0, 0, 1, 1],
        [y_bar, y_bar + h, y_bar + h, y_bar],
        lw=1.3,
        c="black",
    )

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

    if save_path:
        fig.savefig(save_path, bbox_inches="tight")

    return fig, ax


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


def compare_claims(
    res: pd.DataFrame, claims: pd.DataFrame, symbol_to_id: dict[str, str]
) -> pd.DataFrame:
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
        my_dir = "up" if h["log2FoldChange"] > 0 else "down"
        rows.append(
            {
                **c.to_dict(),
                "found_in_my_results": True,
                "my_log2FC": round(float(h["log2FoldChange"]), 3),
                "my_padj": h["padj"],
                "my_significant": (
                    bool(h["padj"] < ALPHA) if pd.notna(h["padj"]) else False
                ),
                "my_direction": my_dir,
                "direction_agrees": my_dir
                == str(c.get("direction_in_paper", "")).strip().lower(),
            }
        )
    return pd.DataFrame(rows)


def compare_target_genes(groups: tuple[str, ...] = ("G3", "G4")) -> list[str]:
    """Count the DUX4 target genes that differ from controls in each group."""
    targets = list(dict.fromkeys(g.split(".")[0] for g in config.DUX4_TARGET_GENES))
    lines, tables, hits = [], [], {}
    for group in groups:
        path = config.RESULTS / "step3_de" / f"de_{group}_vs_Control.csv"
        if not path.exists():
            lines.append(f"[targets] {path.name} not found: {group} skipped")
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
            f"[targets {group}] listed: {len(targets)}  "
            f"in results: {int(sub.index.isin(res.index).sum())}  "
            f"tested (padj not NaN): {int(sub['padj'].notna().sum())}  "
            f"differ (padj < {ALPHA}): {int(significant.sum())}  "
            f"up: {int(up.sum())}  down: {int(down.sum())}"
        )
        tables.append(sub.assign(group=group, significant=significant))
    if len(hits) == 2:
        a, b = groups
        lines.append(
            f"[targets] differ in both {a} and {b}: {len(hits[a] & hits[b])}  "
            f"only {a}: {len(hits[a] - hits[b])}  only {b}: {len(hits[b] - hits[a])}"
        )
    if tables:
        pd.concat(tables).rename_axis("gene_id").to_csv(OUT / "dux4_targets_G3_G4.csv")
    return lines


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    summary: list[str] = []
    gene_names = pd.read_csv(config.GENE_NAMES)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]

    # Part A
    score = biomarker_score(counts, meta, gene_names)
    if score is None:
        summary.append("[score] biomarker_score() is not written yet: part A skipped")
    else:
        score = score.reindex(meta.index)
        summary += compare_score(score, meta)

        # Clustering and STIR comparison on FSHD biopsies only. The controls still
        # define the VST fit and the score baseline.
        is_control = meta["condition"].str.lower().str.contains("control")
        fshd = meta.index[~is_control]
        values = biomarker_vst(counts, meta, gene_names)
        text, clustered = compare_clusters(values[fshd], meta.loc[fshd].copy(), OUT)
        summary.append(
            f"[cluster] FSHD biopsies only (n={len(fshd)}), controls excluded"
        )
        summary += text

        fshd_meta = meta.loc[fshd].assign(my_group=clustered["my_group"])
        plot_stir_comparison(
            score.loc[fshd],
            fshd_meta,
            stir_col="char:stir",
            cluster_col="my_group",
            save_path=OUT / "Stir_plot.png",
        )

    # Part B
    claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
    claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
    if claims.empty:
        summary.append(
            "[claims] paper/paper_claims.csv has no gene rows yet: part B skipped"
        )
    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    for de_file in (
        sorted((config.RESULTS / "step3_de").glob("de_*.csv"))
        if not claims.empty
        else []
    ):
        tag = de_file.stem.removeprefix("de_")
        mine = claims[claims["my_contrast"].fillna("").str.strip().isin(["", tag])]
        if mine.empty:
            continue
        table = compare_claims(pd.read_csv(de_file, index_col=0), mine, symbol_to_id)
        table.to_csv(OUT / f"claims_vs_results_{tag}.csv", index=False)
        found = table[table["found_in_my_results"]]
        summary += [
            f"[{tag}] claimed genes: {len(table)}  found in my results: {len(found)}",
            f"[{tag}] significant in my results (padj < {ALPHA}): {int(found.get('my_significant', pd.Series(dtype=bool)).sum())}",
            f"[{tag}] same direction as the paper: {int(found.get('direction_agrees', pd.Series(dtype=bool)).sum())}",
        ]
    summary += compare_target_genes()

    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
