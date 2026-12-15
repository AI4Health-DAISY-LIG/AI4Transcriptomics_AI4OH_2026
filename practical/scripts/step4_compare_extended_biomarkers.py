
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import pearsonr, spearmanr


ROOT = Path(__file__).resolve().parents[1]
EXTRACT = ROOT / "results/step4_comparison/paper_extraction"
DE = ROOT / "results/step3_de"
OUT = ROOT / "results/step4_comparison/extended_biomarkers"

ALPHA = 0.05
MIN_LFC = 2
MIN_SAMPLES = 9

GROUPS = ["Control", "G1", "G2", "G3", "G4"]

SUPPLEMENTS = {
    "G1": "S5",
    "G2": "S6",
    "G3": "S8",
    "G4": "S10",
}

MODELS = ["with_batch", "without_batch"]

FOUR = ["LEUTX", "KHDC1L", "PRAMEF2", "TRIM43"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def correlation(x, y, method):
    valid = np.isfinite(x) & np.isfinite(y)
    x = x[valid]
    y = y[valid]

    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan

    if method == "pearson":
        return float(pearsonr(x, y).statistic)

    return float(spearmanr(x, y).statistic)


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    print("=" * 72)
    print("STEP 4: EXTENDED BIOMARKER COMPARISON")
    print("=" * 72)

    panel = pd.read_csv(
        EXTRACT / "published_54_gene_panel.csv"
    )

    published = pd.read_csv(
        EXTRACT / "published_extended_biomarkers.csv"
    )

    raw = pd.read_csv(
        ROOT / "data/raw/GSE115650_biopsy_genecounts.csv.gz",
        index_col=0,
    )

    filtered = pd.read_csv(
        ROOT / "data/processed/counts_filtered.csv",
        index_col=0,
    )

    metadata = pd.read_csv(
        ROOT / "data/processed/metadata.csv",
        index_col=0,
    )

    require(len(panel) == 54, "Panel size mismatch")
    require(panel["gene_id"].is_unique, "Duplicate panel IDs")
    require(raw.index.is_unique, "Duplicate raw gene IDs")
    require(filtered.index.is_unique, "Duplicate filtered IDs")
    require(metadata.index.is_unique, "Duplicate metadata IDs")

    require(
        set(raw.columns) == set(metadata.index),
        "Metadata alignment mismatch",
    )

    require(
        set(raw.columns) == set(filtered.columns),
        "Raw and filtered sample mismatch",
    )

    require(
        set(panel["gene_id"]).issubset(raw.index),
        "Published biomarker absent from raw counts",
    )

    metadata = metadata.loc[raw.columns].copy()

    rank = pd.to_numeric(
        metadata["char:rnaseq.rank"], errors="coerce"
    )

    group = (
        "G" + rank.astype("Int64").astype(str)
    ).where(metadata["condition"] == "FSHD", "Control")

    require(group.isin(GROUPS).all(), "Invalid group labels")

    require(
        group.value_counts().to_dict()
        == {"Control": 9, "G1": 10, "G2": 5, "G3": 13, "G4": 6},
        "Unexpected group sizes",
    )

    print("\n1. INPUT VALIDATION")
    print("Published panel:", len(panel))
    print("Raw genes:", len(raw))
    print("Filtered genes:", len(filtered))
    print("Samples:", len(metadata))
    print("Input validation: PASS")

    # ------------------------------------------------------
    # Retention and filtering sensitivity
    # ------------------------------------------------------

    retention = panel.set_index("gene_id").copy()
    counts = raw.loc[retention.index]

    retention["present_in_raw"] = True
    retention["retained"] = retention.index.isin(filtered.index)
    retention["total_counts"] = counts.sum(axis=1)
    retention["mean_counts"] = counts.mean(axis=1)
    retention["maximum_counts"] = counts.max(axis=1)
    retention["samples_nonzero"] = (counts > 0).sum(axis=1)

    for threshold in [5, 10, 20]:
        retention[f"samples_ge_{threshold}"] = (
            counts >= threshold
        ).sum(axis=1)

        retention[f"passes_filter_{threshold}"] = (
            retention[f"samples_ge_{threshold}"] >= MIN_SAMPLES
        )

    require(
        (
            retention["retained"]
            == retention["passes_filter_10"]
        ).all(),
        "Primary filtering reconstruction mismatch",
    )

    require(
        retention["retained"].sum() == 34,
        "Expected 34 retained biomarkers",
    )

    require(
        retention.loc[
            retention["gene_name"].isin(FOUR), "retained"
        ].all(),
        "Principal biomarker retention failure",
    )

    filter_summary = pd.DataFrame([
        {
            "minimum_count": threshold,
            "minimum_samples": MIN_SAMPLES,
            "retained": int(
                retention[f"passes_filter_{threshold}"].sum()
            ),
        }
        for threshold in [5, 10, 20]
    ])

    filter_summary["excluded"] = 54 - filter_summary["retained"]

    filter_summary["retention_percent"] = (
        100 * filter_summary["retained"] / 54
    )

    print("\n2. FILTERING SENSITIVITY")
    print(filter_summary.to_string(index=False))

    # ------------------------------------------------------
    # Subgroup-specific expression
    # ------------------------------------------------------

    excluded = retention.loc[~retention["retained"]].copy()
    excluded_counts = raw.loc[excluded.index]

    means = pd.DataFrame({
        g: excluded_counts.loc[:, group == g].mean(axis=1)
        for g in GROUPS
    })

    prevalence = pd.DataFrame({
        g: (excluded_counts.loc[:, group == g] >= 10).sum(axis=1)
        for g in GROUPS
    })

    means.insert(0, "gene_name", excluded["gene_name"])
    prevalence.insert(0, "gene_name", excluded["gene_name"])

    excluded["highest_mean_group"] = (
        means[GROUPS].idxmax(axis=1)
    )

    excluded["G4_samples_ge_10"] = prevalence["G4"]

    print("\n3. EXCLUDED BIOMARKER EXPRESSION")
    print("Excluded genes:", len(excluded))
    print(
        "Highest mean in G4:",
        (excluded["highest_mean_group"] == "G4").sum(),
    )
    print(
        "At least 10 counts in all six G4 biopsies:",
        (prevalence["G4"] == 6).sum(),
    )

    # ------------------------------------------------------
    # Published versus reconstructed DE
    # ------------------------------------------------------

    comparisons = []
    summaries = []

    for model in MODELS:
        for g, supplement in SUPPLEMENTS.items():

            contrast = f"{g}_vs_Control"

            paper = published.loc[
                published["supplement"] == supplement
            ].copy()

            require(len(paper) == 54, f"Panel mismatch: {supplement}")
            require(paper["gene_id"].is_unique, "Duplicate paper IDs")

            paper = paper.set_index("gene_id")

            require(
                set(paper.index) == set(retention.index),
                f"Published panel IDs mismatch: {supplement}",
            )

            result = pd.read_csv(
                DE / model / f"de_{contrast}.csv",
                index_col=0,
            )

            require(
                result.index.is_unique,
                f"Duplicate result IDs: {model}, {contrast}",
            )

            require(
                set(result.index) == set(filtered.index),
                f"Filtered gene universe mismatch: {model}, {contrast}",
            )

            table = retention[["gene_name", "retained"]].copy()

            table["paper_lfc"] = paper["log2FoldChange"]
            table["paper_padj"] = paper["padj"]

            table["my_lfc"] = result["log2FoldChange"].reindex(
                table.index
            )

            table["my_padj"] = result["padj"].reindex(
                table.index
            )

            table["paper_evaluable"] = (
                table["paper_padj"].notna()
                & np.isfinite(table["paper_lfc"])
            )

            table["my_evaluable"] = (
                table["retained"]
                & table["my_padj"].notna()
                & np.isfinite(table["my_lfc"])
            )

            table["jointly_evaluable"] = (
                table["paper_evaluable"]
                & table["my_evaluable"]
            )

            table["paper_significant"] = (
                table["paper_evaluable"]
                & (table["paper_padj"] < ALPHA)
                & (table["paper_lfc"].abs() >= MIN_LFC)
            )

            table["my_primary_significant"] = (
                table["my_evaluable"]
                & (table["my_padj"] < ALPHA)
            )

            table["my_paper_threshold_significant"] = (
                table["my_primary_significant"]
                & (table["my_lfc"].abs() >= MIN_LFC)
            )

            table["paper_status"] = np.select(
                [
                    ~table["paper_evaluable"],
                    table["paper_significant"],
                ],
                ["unavailable", "significant"],
                default="not_significant",
            )

            table["my_status"] = np.select(
                [
                    ~table["retained"],
                    ~table["my_evaluable"],
                    table["my_paper_threshold_significant"],
                ],
                [
                    "excluded_by_filter",
                    "unavailable",
                    "significant",
                ],
                default="not_significant",
            )

            joint = table.loc[
                table["jointly_evaluable"]
            ].copy()

            p_sig = joint["paper_significant"]
            m_sig = joint["my_paper_threshold_significant"]

            shared = p_sig & m_sig
            paper_only = p_sig & ~m_sig
            my_only = m_sig & ~p_sig
            neither = ~p_sig & ~m_sig

            union = int((p_sig | m_sig).sum())
            shared_n = int(shared.sum())

            direction_agreement = int(
                (
                    np.sign(joint.loc[shared, "paper_lfc"])
                    == np.sign(joint.loc[shared, "my_lfc"])
                ).sum()
            )

            paper_sig_retained = int(
                (
                    table["paper_significant"]
                    & table["retained"]
                ).sum()
            )

            finite_pairs = (
                table["retained"]
                & np.isfinite(table["paper_lfc"])
                & np.isfinite(table["my_lfc"])
            )

            lfc_pairs = table.loc[finite_pairs]

            summaries.append({
                "model": model,
                "group": g,
                "supplement": supplement,
                "published_panel_size": 54,
                "retained_panel_size": int(table["retained"].sum()),
                "paper_evaluable_full": int(
                    table["paper_evaluable"].sum()
                ),
                "paper_significant_full": int(
                    table["paper_significant"].sum()
                ),
                "paper_significant_retained": paper_sig_retained,
                "paper_significant_excluded": int(
                    (
                        table["paper_significant"]
                        & ~table["retained"]
                    ).sum()
                ),
                "my_evaluable": int(table["my_evaluable"].sum()),
                "my_primary_significant": int(
                    table["my_primary_significant"].sum()
                ),
                "my_paper_threshold_significant": int(
                    table["my_paper_threshold_significant"].sum()
                ),
                "jointly_evaluable": len(joint),
                "shared_significant": shared_n,
                "paper_only_significant": int(paper_only.sum()),
                "my_only_significant": int(my_only.sum()),
                "neither_significant": int(neither.sum()),
                "significant_union": union,
                "jaccard": shared_n / union if union else np.nan,
                "shared_direction_agreement": direction_agreement,
                "direction_agreement_percent": (
                    100 * direction_agreement / shared_n
                    if shared_n else np.nan
                ),
                "paper_claim_recovery_percent": (
                    100 * direction_agreement
                    / int(table["paper_significant"].sum())
                    if table["paper_significant"].sum()
                    else np.nan
                ),
                "finite_lfc_pairs": len(lfc_pairs),
                "pearson_lfc": correlation(
                    lfc_pairs["paper_lfc"],
                    lfc_pairs["my_lfc"],
                    "pearson",
                ),
                "spearman_lfc": correlation(
                    lfc_pairs["paper_lfc"],
                    lfc_pairs["my_lfc"],
                    "spearman",
                ),
            })

            table["model"] = model
            table["group"] = g
            table["supplement"] = supplement

            comparisons.append(table.reset_index())

            print(
                f"{model}, {g}: "
                f"paper={int(table['paper_significant'].sum())}/54; "
                f"mine={int(table['my_paper_threshold_significant'].sum())}/34; "
                f"jointly evaluable={len(joint)}; "
                f"shared={shared_n}; PASS"
            )

    detail = pd.concat(comparisons, ignore_index=True)
    summary = pd.DataFrame(summaries)

    require(len(detail) == 432, "Unexpected comparison record count")
    require(len(summary) == 8, "Unexpected summary count")

    require(
        not detail.duplicated(
            ["model", "group", "gene_id"]
        ).any(),
        "Duplicate comparison records",
    )

    primary = summary.loc[
        summary["model"] == "with_batch"
    ].copy()

    require(
        primary["paper_significant_full"].tolist() == [1, 3, 47, 54],
        "Published significance counts mismatch",
    )

    require(
        primary["my_paper_threshold_significant"].tolist()
        == [0, 5, 34, 34],
        "Primary significance counts mismatch",
    )

    # ------------------------------------------------------
    # Save tables
    # ------------------------------------------------------

    retention.to_csv(OUT / "biomarker_retention.csv")
    excluded.to_csv(OUT / "excluded_biomarkers.csv")
    filter_summary.to_csv(OUT / "filtering_sensitivity.csv", index=False)
    means.to_csv(OUT / "excluded_mean_counts_by_group.csv")
    prevalence.to_csv(OUT / "excluded_prevalence_by_group.csv")

    detail.to_csv(
        OUT / "extended_biomarker_gene_comparison.csv",
        index=False,
    )

    summary.to_csv(
        OUT / "extended_biomarker_comparison_summary.csv",
        index=False,
    )

    primary.to_csv(
        OUT / "primary_biomarker_comparison.csv",
        index=False,
    )

    # ------------------------------------------------------
    # Figures
    # ------------------------------------------------------

    fig, ax = plt.subplots(figsize=(7, 5))

    labels = ["Raw", "Count >=5", "Count >=10", "Count >=20"]

    values = [54] + filter_summary["retained"].tolist()

    bars = ax.bar(labels, values, color="#34877d")
    ax.bar_label(bars)
    ax.set_ylim(0, 60)
    ax.set_ylabel("Retained biomarkers")
    ax.set_title("Retention of the published 54-gene panel")
    fig.tight_layout()
    fig.savefig(OUT / "biomarker_filtering_sensitivity.png", dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 10))

    image = ax.imshow(
        np.log2(means[GROUPS].to_numpy() + 1),
        aspect="auto",
        cmap="viridis",
    )

    ax.set_xticks(range(len(GROUPS)), GROUPS)
    ax.set_yticks(range(len(means)), means["gene_name"])
    ax.set_title("Excluded biomarkers: mean raw counts by group")

    fig.colorbar(image, ax=ax, label="log2(mean raw count + 1)")
    fig.tight_layout()
    fig.savefig(OUT / "excluded_biomarker_expression_heatmap.png", dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5))

    x = np.arange(len(primary))
    width = 0.25

    ax.bar(
        x - width,
        primary["paper_significant_full"],
        width,
        label="Paper: full panel (54)",
    )

    ax.bar(
        x,
        primary["paper_significant_retained"],
        width,
        label="Paper: retained panel (34)",
    )

    ax.bar(
        x + width,
        primary["my_paper_threshold_significant"],
        width,
        label="Ours: retained panel (34)",
    )

    ax.set_xticks(x, primary["group"])
    ax.set_ylabel("Significant biomarkers")
    ax.set_title("Published and reconstructed biomarker counts")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "published_vs_my_biomarker_counts.png", dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))

    bottom = np.zeros(len(primary))

    for col, label in [
        ("shared_significant", "Shared"),
        ("paper_only_significant", "Paper only"),
        ("my_only_significant", "Ours only"),
        ("neither_significant", "Neither"),
    ]:
        values = primary[col].to_numpy()

        ax.bar(
            primary["group"],
            values,
            bottom=bottom,
            label=label,
        )

        bottom += values

    ax.set_ylabel("Jointly evaluable biomarkers")
    ax.set_title("Significance agreement on evaluable genes")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "biomarker_significance_overlap.png", dpi=300)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(10, 9))

    for ax, g in zip(axes.flat, SUPPLEMENTS):

        z = detail.loc[
            (detail["model"] == "with_batch")
            & (detail["group"] == g)
            & detail["retained"]
            & np.isfinite(detail["paper_lfc"])
            & np.isfinite(detail["my_lfc"])
        ]

        ax.scatter(
            z["paper_lfc"],
            z["my_lfc"],
            alpha=0.75,
        )

        if len(z):
            low = min(z["paper_lfc"].min(), z["my_lfc"].min())
            high = max(z["paper_lfc"].max(), z["my_lfc"].max())

            ax.plot([low, high], [low, high], "--", color="grey")

        ax.set_title(f"{g} vs Control (n={len(z)})")
        ax.set_xlabel("Published log2FC")
        ax.set_ylabel("Our log2FC")

    fig.tight_layout()
    fig.savefig(OUT / "biomarker_fold_change_agreement.png", dpi=300)
    plt.close(fig)

    # ------------------------------------------------------
    # Report
    # ------------------------------------------------------

    limitations = [
        "Primary low-expression filtering was not changed.",
        "All 54 published biomarkers occur in raw counts.",
        "Twenty biomarkers were excluded by primary filtering.",
        "Alternative filtering assesses retention, not DE significance.",
        "Raw subgroup means are descriptive and unnormalized.",
        "Missing adjusted p-values are not treated as nonsignificant.",
        "Jaccard uses only jointly evaluable biomarkers.",
        "Empty significant unions yield undefined Jaccard.",
        "Fold-change correlations use finite paired estimates.",
        "Correlation requires at least three nonconstant paired values.",
        "Published and reconstructed models may differ.",
        "Published Group 1 sample subset requires consideration.",
        "Expression-defined groups are not independent validation.",
        "No statistical models were refitted.",
    ]

    report = "\n".join([
        "EXTENDED BIOMARKER REPRODUCIBILITY",
        "=" * 72,
        "",
        "FILTERING SENSITIVITY",
        filter_summary.to_string(index=False),
        "",
        "PRIMARY COMPARISON",
        primary.to_string(index=False),
        "",
        "BOTH STATISTICAL MODELS",
        summary.to_string(index=False),
        "",
        "METHODOLOGICAL LIMITATIONS",
        *[f"- {x}" for x in limitations],
        "",
        "ALL ESSENTIAL BIOMARKER COMPARISON CHECKS PASSED",
    ])

    (OUT / "extended_biomarker_comparison_report.txt").write_text(
        report, encoding="utf-8"
    )

    print("\n4. PRIMARY COMPARISON")

    print(primary[[
        "group",
        "paper_significant_full",
        "paper_significant_retained",
        "paper_significant_excluded",
        "my_paper_threshold_significant",
        "jointly_evaluable",
        "shared_significant",
        "paper_only_significant",
        "my_only_significant",
        "jaccard",
        "direction_agreement_percent",
        "pearson_lfc",
        "spearman_lfc",
    ]].to_string(index=False))

    print("\n5. METHODOLOGICAL LIMITATIONS")

    for item in limitations:
        print("-", item)

    print("\n" + "=" * 72)
    print("ALL ESSENTIAL BIOMARKER COMPARISON CHECKS PASSED")
    print("Output directory:", OUT)
    print("=" * 72)


if __name__ == "__main__":
    main()
