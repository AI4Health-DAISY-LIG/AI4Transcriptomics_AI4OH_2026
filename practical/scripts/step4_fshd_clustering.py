"""Hierarchical clustering of biopsies on the four DUX4 target genes (step 4, part A).

The paper uses DESeq2's regularized log (rlog); PyDESeq2 has no rlog, so VST is used.
The paper excerpt gives no distance or linkage: Euclidean distance and Ward linkage
are assumptions (Ward was chosen after comparison with the deposited groups). Genes are not z-scored.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from scipy.cluster.hierarchy import fcluster, linkage  # noqa: E402
from sklearn.metrics import adjusted_rand_score  # noqa: E402

import config  # noqa: E402

N_GROUPS = 4
METRIC = "euclidean"
METHOD = "ward"


def biomarker_vst(
    counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame
) -> pd.DataFrame:
    """VST values of config.BIOMARKERS (genes x samples), fitted without the outliers."""
    inliers = [s for s in counts.columns if s not in config.OUTLIERS]
    dds = DeseqDataSet(
        counts=counts[inliers].T,
        metadata=meta.loc[inliers].copy(),
        design="~1",
        quiet=True,
    )
    dds.vst()
    vst = pd.DataFrame(
        dds.vst_transform(counts.T).T, index=counts.index, columns=counts.columns
    )

    wanted = gene_names[gene_names["gene_name"].isin(config.BIOMARKERS)]
    stripped = vst.index.str.split(".").str[0]
    mask = vst.index.isin(wanted["gene_id"]) | stripped.isin(
        wanted["gene_id_noversion"]
    )
    out = vst.loc[mask]
    if len(out) != len(config.BIOMARKERS):
        raise ValueError(
            f"expected {len(config.BIOMARKERS)} biomarker genes, found {len(out)}"
        )

    symbols = dict(zip(wanted["gene_id_noversion"], wanted["gene_name"]))
    return out.rename(index=lambda g: symbols.get(g.split(".")[0], g))


def cluster_samples(values: pd.DataFrame):
    """Cluster samples; number the groups 1 (lowest mean expression) to 4 (highest)."""
    tree = linkage(values.T.to_numpy(), method=METHOD, metric=METRIC)
    raw = pd.Series(
        fcluster(tree, t=N_GROUPS, criterion="maxclust"), index=values.columns
    )
    order = values.mean(axis=0).groupby(raw).mean().sort_values().index
    relabel = {old: new for new, old in enumerate(order, start=1)}
    return raw.map(relabel).rename("my_group"), tree


def compare_clusters(
    values: pd.DataFrame, meta: pd.DataFrame, out_dir: Path
) -> tuple[list[str], pd.DataFrame]:
    """Cluster, save the table and heatmap, and return summary lines and meta."""
    groups, tree = cluster_samples(values)
    deposited = pd.to_numeric(meta[config.GROUP_COL], errors="coerce").reindex(
        groups.index
    )

    table = pd.DataFrame(
        {
            "my_group": groups,
            "deposited_group": deposited,
            "condition": meta["condition"].reindex(groups.index),
            "outlier": groups.index.isin(config.OUTLIERS),
        }
    )

    meta = meta.assign(my_group=table["my_group"].reindex(meta.index))

    table.to_csv(out_dir / "biomarker_clusters.csv")

    palette = dict(zip(range(1, N_GROUPS + 1), sns.color_palette("YlOrRd", N_GROUPS)))
    grid = sns.clustermap(
        values,
        col_linkage=tree,
        row_cluster=False,
        col_colors=groups.map(palette),
        cmap="viridis",
        figsize=(max(8, 0.25 * values.shape[1]), 5),
        xticklabels=True,
        yticklabels=True,
        cbar_kws={"label": "VST"},
    )
    grid.ax_heatmap.tick_params(axis="x", labelsize=6)
    grid.ax_heatmap.legend(
        handles=[Patch(color=c, label=f"group {g}") for g, c in palette.items()],
        loc="upper left",
        bbox_to_anchor=(1.08, 1),
        fontsize=7,
    )
    grid.savefig(out_dir / "biomarker_clustering.png", dpi=150)
    plt.close(grid.figure)

    lines = [
        f"[cluster] {METHOD} linkage, {METRIC} distance, {N_GROUPS} groups",
        "[cluster] my group (rows) vs deposited group (columns, 0 = none deposited)",
        pd.crosstab(
            table["my_group"], table["deposited_group"].fillna(0).astype(int)
        ).to_string(),
    ]
    both = table.dropna(subset=["deposited_group"])
    if len(both):
        same = int((both["my_group"] == both["deposited_group"]).sum())
        ari = adjusted_rand_score(both["deposited_group"], both["my_group"])
        lines.append(
            f"[cluster] same group number: {same}/{len(both)}  adjusted Rand index: {ari:.3f}"
        )
    return lines, meta
