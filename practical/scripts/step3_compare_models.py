
"""
Step 3.8: Compare differential expression models
with and without sequencing batch adjustment.

The original differential expression results are preserved.
Genes are matched using their Ensembl gene identifiers.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


# ---------------------------------------------------------
# 1. Configuration
# ---------------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

DE_DIR = ROOT / "results" / "step3_de"

WITHOUT_BATCH = DE_DIR / "without_batch"
WITH_BATCH = DE_DIR / "with_batch"

OUT = DE_DIR / "model_comparison"
OUT.mkdir(parents=True, exist_ok=True)

ALPHA = 0.05
EXPECTED_GENES = 19258

COMPARISONS = [
    "FSHD_vs_Control",
    "G1_vs_Control",
    "G2_vs_Control",
    "G3_vs_Control",
    "G4_vs_Control",
]

EXPECTED_COUNTS = {
    "FSHD_vs_Control": (6557, 3543),
    "G1_vs_Control": (3150, 786),
    "G2_vs_Control": (366, 209),
    "G3_vs_Control": (3808, 1888),
    "G4_vs_Control": (9615, 6106),
}


# ---------------------------------------------------------
# 2. Load and validate differential expression results
# ---------------------------------------------------------

def load_results(path):

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df.index.name = "gene_id"

    if not df.index.is_unique:
        raise ValueError(f"Duplicate gene IDs in {path}")

    if not df.index.str.startswith("ENSG").all():
        raise ValueError(f"Expected Ensembl gene IDs in {path}")

    if len(df) != EXPECTED_GENES:
        raise ValueError(
            f"Unexpected gene count in {path}: {len(df)}"
        )

    required = [
        "gene_name",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")

    for col in ["log2FoldChange", "pvalue", "padj"]:
        df[col] = pd.to_numeric(df[col], errors="raise")

    for col in ["pvalue", "padj"]:
        values = df[col].dropna()

        if not values.between(0, 1).all():
            raise ValueError(f"Invalid {col} values in {path}")

    return df


# ---------------------------------------------------------
# 3. Classify statistical significance
# ---------------------------------------------------------

def significance_status(padj):

    return np.select(
        [
            padj.isna(),
            padj < ALPHA,
        ],
        [
            "unavailable",
            "significant",
        ],
        default="not_significant",
    )


# ---------------------------------------------------------
# 4. Fold-change correlation plot
# ---------------------------------------------------------

def plot_fold_changes(merged, comparison, pearson, spearman):

    x = merged["log2FoldChange_without"]
    y = merged["log2FoldChange_with"]

    valid = np.isfinite(x) & np.isfinite(y)

    fig, ax = plt.subplots(figsize=(8, 7))

    colors = {
        "Neither": "lightgrey",
        "Unadjusted only": "steelblue",
        "Adjusted only": "darkorange",
        "Shared": "firebrick",
    }

    for category, color in colors.items():

        mask = valid & (merged["overlap_category"] == category)

        ax.scatter(
            x[mask],
            y[mask],
            s=9,
            alpha=0.55,
            color=color,
            label=category,
            rasterized=True,
        )

    lower = min(x[valid].min(), y[valid].min())
    upper = max(x[valid].max(), y[valid].max())

    ax.plot(
        [lower, upper],
        [lower, upper],
        linestyle="--",
        color="black",
        linewidth=1,
    )

    ax.axhline(0, color="grey", linewidth=0.7)
    ax.axvline(0, color="grey", linewidth=0.7)

    ax.set_xlabel("Log2 fold change without batch")
    ax.set_ylabel("Log2 fold change with batch")

    ax.set_title(
        f"{comparison}\n"
        f"Pearson r = {pearson:.3f}; "
        f"Spearman rho = {spearman:.3f}"
    )

    ax.legend(fontsize=9)

    fig.tight_layout()

    fig.savefig(
        OUT / f"fold_change_comparison_{comparison}.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


# ---------------------------------------------------------
# 5. Compare one contrast
# ---------------------------------------------------------

def compare_contrast(comparison):

    unadjusted = load_results(
        WITHOUT_BATCH / f"de_{comparison}.csv"
    )

    adjusted = load_results(
        WITH_BATCH / f"de_{comparison}.csv"
    )

    if set(unadjusted.index) != set(adjusted.index):
        raise ValueError(
            f"Gene identifiers differ for {comparison}"
        )

   
    columns = [
        "gene_name",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]

    merged = unadjusted[columns].merge(
        adjusted[columns],
        how="inner",
        left_index=True,
        right_index=True,
        suffixes=("_without", "_with"),
        validate="one_to_one",
    )

    merged["gene_name"] = (
        merged["gene_name_without"]
        .combine_first(merged["gene_name_with"])
    )

    merged["status_without"] = significance_status(
        merged["padj_without"]
    )


    merged["status_with"] = significance_status(
        merged["padj_with"]
    )

    sig_without = merged["status_without"] == "significant"
    sig_with = merged["status_with"] == "significant"

    shared = sig_without & sig_with
    without_only = sig_without & ~sig_with
    with_only = ~sig_without & sig_with
    neither = ~sig_without & ~sig_with

    merged["overlap_category"] = np.select(
        [shared, without_only, with_only],
        ["Shared", "Unadjusted only", "Adjusted only"],
        default="Neither",
    )

    n_without = int(sig_without.sum())
    n_with = int(sig_with.sum())
    n_shared = int(shared.sum())
    n_without_only = int(without_only.sum())
    n_with_only = int(with_only.sum())
    n_neither = int(neither.sum())

    expected = EXPECTED_COUNTS[comparison]

    if (n_without, n_with) != expected:
        raise ValueError(
            f"Significant gene counts differ from previous "
            f"results for {comparison}: "
            f"{(n_without, n_with)} versus {expected}"
        )

    union = int((sig_without | sig_with).sum())

    jaccard = n_shared / union if union else np.nan

    retention = (
        100 * n_shared / n_without
        if n_without else np.nan
    )

    reduction = (
        100 * (n_without - n_with) / n_without
        if n_without else np.nan
    )

    x = merged["log2FoldChange_without"]
    y = merged["log2FoldChange_with"]

    valid = np.isfinite(x) & np.isfinite(y)

    pearson = pearsonr(x[valid], y[valid])[0]
    spearman = spearmanr(x[valid], y[valid])[0]

    valid_direction = (
        valid & (x != 0) & (y != 0)
    )

    same_direction = (
        valid_direction & (np.sign(x) == np.sign(y))
    )

    opposite_direction = (
        valid_direction & (np.sign(x) != np.sign(y))
    )

    shared_same = int((shared & same_direction).sum())
    shared_opposite = int(
        (shared & opposite_direction).sum()
    )

    shared_direction_evaluable = (
        shared_same + shared_opposite
    )

    direction_agreement = (
        100 * shared_same / shared_direction_evaluable
        if shared_direction_evaluable else np.nan
    )

    merged["direction_agreement"] = np.select(
        [same_direction, opposite_direction],
        ["same", "opposite"],
        default="unavailable_or_zero",
    )

    merged["log2FC_change_after_adjustment"] = y - x

    lost_significance = int(
        (
            sig_without
            & (merged["status_with"] == "not_significant")
        ).sum()
    )

    gained_significance = int(
        (
            sig_with
            & (merged["status_without"] == "not_significant")
        ).sum()
    )

    significant_to_unavailable = int(
        (
            sig_without
            & (merged["status_with"] == "unavailable")
        ).sum()
    )

    unavailable_to_significant = int(
        (
            sig_with
            & (merged["status_without"] == "unavailable")
        ).sum()
    )

    # Validate overlap arithmetic.

    assert n_without == n_shared + n_without_only
    assert n_with == n_shared + n_with_only

    assert (
        n_shared
        + n_without_only
        + n_with_only
        + n_neither
        == EXPECTED_GENES
    )

    assert (
        n_without_only
        == lost_significance + significant_to_unavailable
    )

    assert (
        n_with_only
        == gained_significance + unavailable_to_significant
    )

    # Save complete gene-level comparison.

    merged.to_csv(
        OUT / f"gene_comparison_{comparison}.csv"
    )

    # Save significant gene subsets.

    for category, mask in [
        ("shared", shared),
        ("unadjusted_only", without_only),
        ("adjusted_only", with_only),
    ]:

        merged.loc[mask].to_csv(
            OUT / f"{category}_{comparison}.csv"
        )

    # Save significance transition matrix.

    status_order = [
        "significant",
        "not_significant",
        "unavailable",
    ]

    transitions = pd.crosstab(
        merged["status_without"],
        merged["status_with"],
    ).reindex(
        index=status_order,
        columns=status_order,
        fill_value=0,
    )

    transitions.index.name = "without_batch"
    transitions.columns.name = "with_batch"

    transitions.to_csv(
        OUT / f"significance_transitions_{comparison}.csv"
    )

    plot_fold_changes(
        merged,
        comparison,
        pearson,
        spearman,
    )

    return {
        "comparison": comparison,
        "genes_matched": len(merged),
        "significant_without": n_without,
        "significant_with": n_with,
        "shared_significant": n_shared,
        "unadjusted_only": n_without_only,
        "adjusted_only": n_with_only,
        "neither_significant": n_neither,
        "significant_union": union,
        "jaccard_similarity": jaccard,
        "retention_percent": retention,
        "net_reduction_percent": reduction,
        "finite_lfc_pairs": int(valid.sum()),
        "pearson_lfc": pearson,
        "spearman_lfc": spearman,
        "shared_same_direction": shared_same,
        "shared_opposite_direction": shared_opposite,
        "shared_direction_not_evaluable": (
            n_shared - shared_direction_evaluable
        ),
        "shared_direction_agreement_percent": (
            direction_agreement
        ),
        "missing_padj_without": int(
            merged["padj_without"].isna().sum()
        ),
        "missing_padj_with": int(
            merged["padj_with"].isna().sum()
        ),
        "lost_significance": lost_significance,
        "gained_significance": gained_significance,
        "significant_to_unavailable": (
            significant_to_unavailable
        ),
        "unavailable_to_significant": (
            unavailable_to_significant
        ),
    }


# ---------------------------------------------------------
# 6. Summary comparison figures
# ---------------------------------------------------------

def plot_summary(summary):

    labels = summary["comparison"].str.replace(
        "_vs_Control", "", regex=False
    )

    positions = np.arange(len(summary))

    # Figure 1: Significant gene counts.

    fig, ax = plt.subplots(figsize=(10, 6))

    width = 0.36

    bars1 = ax.bar(
        positions - width / 2,
        summary["significant_without"],
        width,
        label="Without batch",
        color="steelblue",
    )

    bars2 = ax.bar(
        positions + width / 2,
        summary["significant_with"],
        width,
        label="With batch",
        color="darkorange",
    )

    ax.bar_label(bars1, padding=3, fontsize=9)
    ax.bar_label(bars2, padding=3, fontsize=9)

    ax.set_xticks(positions, labels)
    ax.set_ylabel("Significant genes")
    ax.set_title("Differential expression before and after batch adjustment")
    ax.legend()
    ax.margins(y=0.12)

    fig.tight_layout()

    fig.savefig(
        OUT / "significant_gene_counts.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    # Figure 2: Gene-set overlap.

    fig, ax = plt.subplots(figsize=(10, 6))

    shared = summary["shared_significant"]
    without_only = summary["unadjusted_only"]
    with_only = summary["adjusted_only"]

    ax.bar(
        positions,
        without_only,
        label="Unadjusted only",
        color="steelblue",
    )

    ax.bar(
        positions,
        shared,
        bottom=without_only,
        label="Shared",
        color="firebrick",
    )

    ax.bar(
        positions,
        with_only,
        bottom=without_only + shared,
        label="Adjusted only",
        color="darkorange",
    )

    ax.set_xticks(positions, labels)
    ax.set_ylabel("Number of genes")
    ax.set_title("Overlap of significant gene sets")
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUT / "significant_gene_overlap.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    # Figure 3: Jaccard similarity.

    fig, ax = plt.subplots(figsize=(9, 5))

    bars = ax.bar(
        positions,
        summary["jaccard_similarity"],
        color="steelblue",
    )

    ax.bar_label(bars, fmt="%.3f", padding=3)

    ax.set_xticks(positions, labels)
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("Jaccard similarity")
    ax.set_title("Agreement between significant gene sets")

    fig.tight_layout()

    fig.savefig(
        OUT / "jaccard_similarity.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    # Figure 4: Fold-change correlations.

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.bar(
        positions - width / 2,
        summary["pearson_lfc"],
        width,
        label="Pearson",
        color="steelblue",
    )

    ax.bar(
        positions + width / 2,
        summary["spearman_lfc"],
        width,
        label="Spearman",
        color="darkorange",
    )

    ax.set_xticks(positions, labels)
    ax.set_ylim(-1.05, 1.05)
    ax.set_ylabel("Correlation coefficient")
    ax.set_title("Log2 fold-change agreement between models")
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUT / "fold_change_correlations.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


# ---------------------------------------------------------
# 7. Main analysis
# ---------------------------------------------------------

def main():

    lines = []

    def report(message=""):
        print(message)
        lines.append(str(message))

    report("=" * 65)
    report("STEP 3.8: GENE-LEVEL MODEL COMPARISON")
    report("=" * 65)

    report(f"Adjusted p-value threshold: {ALPHA}")
    report(f"Expected genes per comparison: {EXPECTED_GENES}")
    report("Matching variable: Ensembl gene ID")
    report("Original differential expression files preserved.")
    report()

    results = []

    for comparison in COMPARISONS:

        result = compare_contrast(comparison)
        results.append(result)

        report("-" * 65)
        report(f"COMPARISON: {comparison}")
        report("-" * 65)

        for key, value in result.items():

            if key == "comparison":
                continue

            if isinstance(value, (float, np.floating)):
                report(f"{key}: {value:.6f}")
            else:
                report(f"{key}: {value}")

        report("Validation status: PASS")
        report()

    summary = pd.DataFrame(results)

    summary.to_csv(
        OUT / "model_comparison_summary.csv",
        index=False,
    )

    plot_summary(summary)

    report("=" * 65)
    report("SIGNIFICANT GENE OVERLAP SUMMARY")
    report("=" * 65)

    overlap_columns = [
        "comparison",
        "significant_without",
        "significant_with",
        "shared_significant",
        "unadjusted_only",
        "adjusted_only",
        "jaccard_similarity",
    ]

    report(
        summary[overlap_columns]
        .round(4)
        .to_string(index=False)
    )

    report()
    report("=" * 65)
    report("FOLD-CHANGE AGREEMENT SUMMARY")
    report("=" * 65)

    correlation_columns = [
        "comparison",
        "pearson_lfc",
        "spearman_lfc",
        "shared_same_direction",
        "shared_opposite_direction",
        "shared_direction_agreement_percent",
    ]

    report(
        summary[correlation_columns]
        .round(4)
        .to_string(index=False)
    )

    report()
    report("INTERPRETATION NOTES")

    report(
        "Unadjusted-only and adjusted-only categories may "
        "include genes with unavailable adjusted p-values."
    )

    report(
        "Significance transitions distinguish unavailable "
        "tests from tested but nonsignificant genes."
    )

    report(
        "Fold-change correlations use all matched genes "
        "with finite estimates in both models."
    )

    report(
        "Direction agreement is calculated among shared "
        "significant genes with finite nonzero fold changes."
    )

    report(
        "High correlation does not establish absence "
        "of confounding or model validity."
    )

    report(
        "The comparison does not fit new differential "
        "expression models."
    )

    report()
    report(f"Comparisons completed: {len(results)}/5")
    report("OVERALL VALIDATION STATUS: PASS")
    report(f"Results saved in: {OUT}")
    report("=" * 65)

    (OUT / "model_comparison_report.txt").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
