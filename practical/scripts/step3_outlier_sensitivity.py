
"""
Step 3.13: Targeted outlier sensitivity analysis.

Temporarily excludes two potential PCA outliers
from the batch-adjusted subgroup model.

Primary differential expression results and
original input files remain unchanged.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
DE_DIR = ROOT / "results" / "step3_de"
OUT = DE_DIR / "outlier_sensitivity"

EXCLUDED = ["32-0016", "01-0037"]

ALPHA = 0.05
DESIGN = "~ batch + group"
EXPECTED_GENES = 19258

BIOMARKERS = {
    "LEUTX": "ENSG00000213921.6",
    "KHDC1L": "ENSG00000256980.4",
    "PRAMEF2": "ENSG00000120952.4",
    "TRIM43": "ENSG00000144015.4",
}


def significance_status(padj):
    return np.select(
        [
            padj.isna(),
            padj.lt(ALPHA),
        ],
        [
            "Unavailable",
            "Significant",
        ],
        default="Not significant",
    )


def summarize(df, label, n_samples, n_g1):
    sig = df["padj"].lt(ALPHA)

    return {
        "analysis": label,
        "total_samples": n_samples,
        "group1_samples": n_g1,
        "control_samples": 9,
        "input_genes": len(df),
        "valid_pvalue": int(df["pvalue"].notna().sum()),
        "valid_padj": int(df["padj"].notna().sum()),
        "missing_padj": int(df["padj"].isna().sum()),
        "significant": int(sig.sum()),
        "upregulated": int(
            (sig & df["log2FoldChange"].gt(0)).sum()
        ),
        "downregulated": int(
            (sig & df["log2FoldChange"].lt(0)).sum()
        ),
    }


def main():
    print("=" * 70)
    print("STEP 3.13: OUTLIER SENSITIVITY ANALYSIS")
    print("=" * 70)

    counts = pd.read_csv(
        PROCESSED / "counts_filtered.csv",
        index_col=0,
    )

    meta = pd.read_csv(
        PROCESSED / "metadata.csv",
        index_col=0,
    )

    if counts.shape != (19258, 43):
        raise ValueError("Unexpected count matrix dimensions")

    if not counts.index.is_unique:
        raise ValueError("Duplicate gene identifiers")

    if not counts.columns.is_unique:
        raise ValueError("Duplicate sample identifiers")

    if not meta.index.is_unique:
        raise ValueError("Duplicate metadata sample identifiers")

    if set(counts.columns) != set(meta.index):
        raise ValueError("Count and metadata sample mismatch")

    meta = meta.loc[counts.columns].copy()

    values = counts.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError("Invalid count values")

    if (values < 0).any():
        raise ValueError("Negative counts")

    if not np.equal(values, np.floor(values)).all():
        raise ValueError("Non-integer counts")

    if meta["char:batch"].isna().any():
        raise ValueError("Missing batch labels")

    if not meta["condition"].isin(
        ["Control", "FSHD"]
    ).all():
        raise ValueError("Unexpected condition labels")

    meta["batch"] = meta["char:batch"].astype(str)

    rank = pd.to_numeric(
        meta["char:rnaseq.rank"],
        errors="coerce",
    )

    fshd = meta["condition"].eq("FSHD")

    if not rank[fshd].isin([1, 2, 3, 4]).all():
        raise ValueError("Invalid FSHD group labels")

    meta["group"] = (
        "G" + rank.astype("Int64").astype(str)
    ).where(rank.notna())

    meta.loc[
        meta["condition"].eq("Control"),
        "group",
    ] = "Control"

    if meta["group"].isna().any():
        raise ValueError("Missing group labels")

    if not set(EXCLUDED).issubset(meta.index):
        raise ValueError("Excluded sample IDs not found")

    excluded_meta = meta.loc[EXCLUDED].copy()

    if not excluded_meta["group"].eq("G1").all():
        raise ValueError("Excluded samples must belong to G1")

    print("\nTemporarily excluded samples:")

    print(
        excluded_meta[
            ["condition", "batch", "group"]
        ].to_string()
    )

    original_design = pd.crosstab(
        meta["batch"],
        meta["group"],
    )

    reduced_meta = meta.drop(index=EXCLUDED).copy()

    reduced_counts = counts.loc[
        :, reduced_meta.index
    ].copy()

    if reduced_counts.shape != (19258, 41):
        raise ValueError("Unexpected reduced count dimensions")

    if reduced_counts.sum(axis=0).eq(0).any():
        raise ValueError("Empty sample library")

    if reduced_counts.sum(axis=1).eq(0).any():
        raise ValueError(
            "All-zero genes after exclusion; "
            "review before proceeding"
        )

    expected_groups = {
        "Control": 9,
        "G1": 8,
        "G2": 5,
        "G3": 13,
        "G4": 6,
    }

    observed_groups = (
        reduced_meta["group"]
        .value_counts()
        .to_dict()
    )

    if observed_groups != expected_groups:
        raise ValueError("Unexpected reduced group sizes")

    reduced_design = pd.crosstab(
        reduced_meta["batch"],
        reduced_meta["group"],
    )

    print("\nOriginal sample distribution:")
    print(original_design.to_string())

    print("\nReduced sample distribution:")
    print(reduced_design.to_string())

    # Check the additive design matrix before fitting.
    design_matrix = pd.get_dummies(
        reduced_meta[["batch", "group"]],
        drop_first=True,
        dtype=float,
    )

    design_matrix.insert(0, "Intercept", 1.0)

    matrix_rank = np.linalg.matrix_rank(
        design_matrix.to_numpy()
    )

    n_columns = design_matrix.shape[1]

    print("\nPre-fit design matrix:")
    print("Shape:", design_matrix.shape)
    print("Rank:", matrix_rank)
    print("Columns:", n_columns)

    if matrix_rank != n_columns:
        raise ValueError("Reduced design is rank deficient")

    if n_columns != 8:
        raise ValueError("Unexpected number of design columns")

    print("Design identifiability: PASS")

    primary = pd.read_csv(
        DE_DIR / "with_batch" / "de_G1_vs_Control.csv",
        index_col=0,
    )

    if not primary.index.is_unique:
        raise ValueError("Duplicate primary result gene IDs")

    if set(primary.index) != set(counts.index):
        raise ValueError("Primary gene universe mismatch")

    if primary["padj"].lt(ALPHA).sum() != 786:
        raise ValueError("Unexpected primary G1 result")

    # Refit the joint subgroup model with 41 samples.
    x = reduced_counts.T.astype(int)

    fit_meta = reduced_meta[
        ["batch", "group"]
    ].copy()

    print("\nFitting reduced PyDESeq2 model...")
    print("Design:", DESIGN)
    print("Samples:", len(x))
    print("Genes:", x.shape[1])

    dds = DeseqDataSet(
        counts=x,
        metadata=fit_meta,
        design=DESIGN,
        refit_cooks=True,
        n_cpus=2,
        quiet=True,
    )

    fitted_design = dds.obsm["design_matrix"]

    fitted_rank = np.linalg.matrix_rank(
        np.asarray(fitted_design, dtype=float)
    )

    print("Actual fitted design shape:", fitted_design.shape)
    print("Actual fitted design rank:", fitted_rank)

    if fitted_rank != fitted_design.shape[1]:
        raise ValueError("Actual fitted design is rank deficient")

    dds.deseq2()

    print("\nTesting G1 versus Control...")

    stats = DeseqStats(
        dds,
        contrast=["group", "G1", "Control"],
        alpha=ALPHA,
        cooks_filter=True,
        independent_filter=True,
        quiet=True,
    )

    stats.summary()

    reduced = stats.results_df.copy()

    if not reduced.index.is_unique:
        raise ValueError("Duplicate reduced result gene IDs")

    if set(reduced.index) != set(primary.index):
        raise ValueError("Reduced gene universe mismatch")

    reduced.insert(
        0,
        "gene_name",
        primary["gene_name"].reindex(reduced.index),
    )

    reduced = reduced.sort_values("padj")

    columns = [
        "gene_name",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]

    merged = primary[columns].merge(
        reduced[columns],
        left_index=True,
        right_index=True,
        how="inner",
        suffixes=("_primary", "_reduced"),
        validate="one_to_one",
    )

    if len(merged) != EXPECTED_GENES:
        raise ValueError("Incomplete gene matching")

    merged["gene_name"] = merged[
        "gene_name_primary"
    ].combine_first(
        merged["gene_name_reduced"]
    )

    merged["status_primary"] = significance_status(
        merged["padj_primary"]
    )

    merged["status_reduced"] = significance_status(
        merged["padj_reduced"]
    )

    sig_primary = merged["padj_primary"].lt(ALPHA)
    sig_reduced = merged["padj_reduced"].lt(ALPHA)

    shared = sig_primary & sig_reduced
    primary_only = sig_primary & ~sig_reduced
    reduced_only = sig_reduced & ~sig_primary
    union = sig_primary | sig_reduced

    n_primary = int(sig_primary.sum())
    n_reduced = int(sig_reduced.sum())
    n_shared = int(shared.sum())

    jaccard = (
        n_shared / int(union.sum())
        if union.any()
        else np.nan
    )

    retention = (
        100 * n_shared / n_primary
        if n_primary
        else np.nan
    )

    merged["delta_log2FoldChange"] = (
        merged["log2FoldChange_reduced"]
        - merged["log2FoldChange_primary"]
    )

    finite = (
        np.isfinite(merged["log2FoldChange_primary"])
        & np.isfinite(merged["log2FoldChange_reduced"])
    )

    paired_lfc = merged.loc[
        finite,
        [
            "log2FoldChange_primary",
            "log2FoldChange_reduced",
        ],
    ]

    pearson = paired_lfc.corr(
        method="pearson"
    ).iloc[0, 1]

    spearman = paired_lfc.corr(
        method="spearman"
    ).iloc[0, 1]

    shared_finite = shared & finite

    same_direction = (
        np.sign(merged["log2FoldChange_primary"])
        == np.sign(merged["log2FoldChange_reduced"])
    )

    n_direction_agreement = int(
        (shared_finite & same_direction).sum()
    )

    n_direction_disagreement = int(
        (shared_finite & ~same_direction).sum()
    )

    summary = pd.DataFrame(
        [
            summarize(
                primary, "Primary", 43, 10
            ),
            summarize(
                reduced, "Outliers excluded", 41, 8
            ),
        ]
    )

    overlap = pd.DataFrame(
        [
            {
                "primary_significant": n_primary,
                "reduced_significant": n_reduced,
                "shared_significant": n_shared,
                "primary_only": int(primary_only.sum()),
                "reduced_only": int(reduced_only.sum()),
                "jaccard_similarity": jaccard,
                "primary_retention_percent": retention,
                "finite_lfc_pairs": int(finite.sum()),
                "pearson_lfc": pearson,
                "spearman_lfc": spearman,
                "shared_direction_agreement":
                    n_direction_agreement,
                "shared_direction_disagreement":
                    n_direction_disagreement,
                "shared_direction_unavailable":
                    int((shared & ~finite).sum()),
            }
        ]
    )

    transitions = pd.crosstab(
        merged["status_primary"],
        merged["status_reduced"],
    )

    biomarker_rows = []

    for gene, gene_id in BIOMARKERS.items():

        if gene_id not in merged.index:
            raise ValueError(f"Missing biomarker: {gene}")

        row = merged.loc[gene_id]

        biomarker_rows.append(
            {
                "gene_name": gene,
                "gene_id": gene_id,
                "log2FoldChange_primary":
                    row["log2FoldChange_primary"],
                "log2FoldChange_reduced":
                    row["log2FoldChange_reduced"],
                "padj_primary": row["padj_primary"],
                "padj_reduced": row["padj_reduced"],
                "status_primary": row["status_primary"],
                "status_reduced": row["status_reduced"],
            }
        )

    biomarkers = pd.DataFrame(biomarker_rows)

    top10 = (
        reduced.reset_index()
        .rename(columns={reduced.index.name or "index": "gene_id"})
        .dropna(subset=["padj"])
        .sort_values(["padj", "pvalue", "gene_id"])
        .head(10)
        .copy()
    )

    top10.insert(0, "rank", range(1, len(top10) + 1))

    OUT.mkdir(parents=True, exist_ok=True)

    tables = {
        "excluded_samples.csv": excluded_meta,
        "original_batch_group_distribution.csv":
            original_design,
        "reduced_batch_group_distribution.csv":
            reduced_design,
        "reduced_design_matrix.csv":
            pd.DataFrame(fitted_design, index=fit_meta.index),
        "de_G1_vs_Control_reduced.csv": reduced,
        "gene_comparison_G1.csv": merged,
        "significant_shared.csv": merged.loc[shared],
        "significant_primary_only.csv":
            merged.loc[primary_only],
        "significant_reduced_only.csv":
            merged.loc[reduced_only],
        "significance_transitions.csv": transitions,
    }

    for filename, table in tables.items():
        table.to_csv(
            OUT / filename,
            float_format="%.15g",
        )

    summary.to_csv(
        OUT / "outlier_sensitivity_summary.csv",
        index=False,
    )

    overlap.to_csv(
        OUT / "outlier_overlap_metrics.csv",
        index=False,
        float_format="%.15g",
    )

    biomarkers.to_csv(
        OUT / "biomarker_outlier_comparison.csv",
        index=False,
        float_format="%.15g",
    )

    top10.to_csv(
        OUT / "top10_G1_reduced.csv",
        index=False,
        float_format="%.15g",
    )

    # Figure 1: significant gene counts.
    fig, ax = plt.subplots(figsize=(7, 5))

    labels = ["Primary\n43 samples", "Reduced\n41 samples"]

    up = summary["upregulated"].to_numpy()
    down = summary["downregulated"].to_numpy()

    ax.bar(
        labels, up,
        color="#C94B4B",
        label="Upregulated",
    )

    ax.bar(
        labels, down,
        bottom=up,
        color="#5285B5",
        label="Downregulated",
    )

    for i, total in enumerate(up + down):
        ax.text(
            i, total,
            str(total),
            ha="center",
            va="bottom",
        )

    ax.set_ylim(0, max(1, max(up + down)) * 1.15)
    ax.set_ylabel("Significant genes")
    ax.set_title("G1 vs Control: outlier sensitivity")
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUT / "outlier_significant_gene_counts.png",
        dpi=300,
    )

    plt.close(fig)

    # Figure 2: fold-change agreement.
    fig, ax = plt.subplots(figsize=(7, 7))

    ax.scatter(
        merged.loc[finite, "log2FoldChange_primary"],
        merged.loc[finite, "log2FoldChange_reduced"],
        s=5,
        color="gray",
        alpha=0.25,
        label="All evaluable genes",
    )

    ax.scatter(
        merged.loc[shared_finite, "log2FoldChange_primary"],
        merged.loc[shared_finite, "log2FoldChange_reduced"],
        s=9,
        color="#C94B4B",
        alpha=0.65,
        label="Significant in both",
    )

    limits = paired_lfc.to_numpy()

    low = float(np.min(limits))
    high = float(np.max(limits))

    ax.plot(
        [low, high],
        [low, high],
        "k--",
        linewidth=1,
    )

    ax.axhline(0, color="gray", linewidth=0.6)
    ax.axvline(0, color="gray", linewidth=0.6)

    ax.set_xlabel("Primary log2 fold change")
    ax.set_ylabel("Reduced log2 fold change")

    ax.set_title(
        f"G1 fold-change agreement\n"
        f"Pearson r = {pearson:.3f}; "
        f"Spearman rho = {spearman:.3f}"
    )

    ax.legend()
    fig.tight_layout()

    fig.savefig(
        OUT / "outlier_fold_change_comparison.png",
        dpi=300,
    )

    plt.close(fig)

    # Figure 3: reduced-model raw p-value histogram.
    fig, ax = plt.subplots(figsize=(7, 5))

    ax.hist(
        reduced["pvalue"].dropna(),
        bins=np.linspace(0, 1, 51),
        color="#5285B5",
        edgecolor="white",
    )

    ax.set_xlabel("Raw p-value")
    ax.set_ylabel("Number of genes")
    ax.set_title("G1 vs Control: reduced model")

    fig.tight_layout()

    fig.savefig(
        OUT / "outlier_reduced_pvalue_histogram.png",
        dpi=300,
    )

    plt.close(fig)

    report = "\n".join(
        [
            "STEP 3.13: OUTLIER SENSITIVITY REPORT",
            "=" * 70,
            "Design: ~ batch + group",
            "Contrast: G1 versus Control",
            "Temporarily excluded: 32-0016, 01-0037",
            "Primary samples: 43",
            "Reduced samples: 41",
            "Primary G1 samples: 10",
            "Reduced G1 samples: 8",
            "Control samples: 9",
            f"Input genes: {EXPECTED_GENES}",
            f"Pre-fit design rank: {matrix_rank}/{n_columns}",
            f"Actual fitted design rank: "
            f"{fitted_rank}/{fitted_design.shape[1]}",
            "",
            "DIFFERENTIAL EXPRESSION SUMMARY",
            summary.to_string(index=False),
            "",
            "OVERLAP AND FOLD-CHANGE AGREEMENT",
            overlap.T.to_string(header=False),
            "",
            "SIGNIFICANCE STATUS TRANSITIONS",
            transitions.to_string(),
            "",
            "DUX4 BIOMARKER COMPARISON",
            biomarkers.to_string(index=False),
            "",
            "TOP 10 REDUCED-MODEL GENES",
            top10[
                [
                    "rank",
                    "gene_name",
                    "gene_id",
                    "log2FoldChange",
                    "padj",
                ]
            ].to_string(index=False),
            "",
            "Primary input and DE files preserved.",
            "No permanent sample exclusion.",
            "VALIDATION STATUS: PASS",
        ]
    )

    (OUT / "outlier_sensitivity_report.txt").write_text(
        report + "\n",
        encoding="utf-8",
    )

    print()
    print(report)
    print()
    print("Results saved in:", OUT)
    print("=" * 70)


if __name__ == "__main__":
    main()
