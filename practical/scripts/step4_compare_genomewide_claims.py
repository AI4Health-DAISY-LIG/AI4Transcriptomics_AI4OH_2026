
"""Step 4: genome-wide comparison of published DE claims.

Compare published significant gene-contrast records against
the existing batch-adjusted and unadjusted PyDESeq2 results.

No statistical models are refitted.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

OUT = (
    ROOT / "results" / "step4_comparison"
    / "genomewide_claims"
)

DE_ROOT = ROOT / "results" / "step3_de"

CLAIMS_FILE = ROOT / "paper" / "paper_claims.csv"

RAW_FILE = (
    ROOT / "data" / "raw"
    / "GSE115650_biopsy_genecounts.csv.gz"
)

FILTERED_FILE = (
    ROOT / "data" / "processed"
    / "counts_filtered.csv"
)

ALPHA = 0.05
MIN_ABS_LFC = 2.0

MODELS = ["with_batch", "without_batch"]

CONTRASTS = [
    "G1_vs_Control",
    "G2_vs_Control",
    "G3_vs_Control",
    "G4_vs_Control",
]

EXPECTED = {
    "G1_vs_Control": 393,
    "G2_vs_Control": 303,
    "G3_vs_Control": 816,
    "G4_vs_Control": 2826,
}

STATUS_ORDER = [
    "absent_from_raw",
    "excluded_by_filter",
    "statistics_unavailable",
    "threshold_not_met",
    "opposite_direction",
    "reproduced",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def percentage(numerator, denominator):
    return (
        100.0 * numerator / denominator
        if denominator > 0 else np.nan
    )


def correlation(x, y, method):
    x = pd.Series(x)
    y = pd.Series(y)

    valid = np.isfinite(x) & np.isfinite(y)
    x = x.loc[valid]
    y = y.loc[valid]

    if (
        len(x) < 3
        or x.nunique() < 2
        or y.nunique() < 2
    ):
        return np.nan

    return x.corr(y, method=method)


def read_counts(path):
    counts = pd.read_csv(path, index_col=0)
    counts.index = counts.index.astype(str)

    require(
        counts.index.is_unique,
        f"Duplicate gene IDs in {path}",
    )

    return counts


def validate_claims(claims):
    required = [
        "claim_id",
        "figure_or_table",
        "comparison",
        "my_contrast",
        "gene",
        "direction_in_paper",
        "value_in_paper",
        "notes",
    ]

    require(
        list(claims.columns) == required,
        "Unexpected paper claims schema",
    )

    require(
        not claims.isna().any().any(),
        "Missing published claim values",
    )

    require(
        claims["claim_id"].is_unique,
        "Duplicate claim IDs",
    )

    require(
        not claims.duplicated(
            ["my_contrast", "gene"]
        ).any(),
        "Duplicate contrast-gene pairs",
    )

    require(
        claims.groupby("my_contrast")
        .size().to_dict() == EXPECTED,
        "Unexpected published contrast sizes",
    )

    require(
        claims["gene"].str.fullmatch(
            r"ENSG\d+\.\d+"
        ).all(),
        "Invalid versioned Ensembl IDs",
    )

    require(
        np.isfinite(claims["value_in_paper"]).all(),
        "Nonfinite published fold changes",
    )

    require(
        (
            claims["value_in_paper"].abs()
            >= MIN_ABS_LFC
        ).all(),
        "Published fold-change threshold violated",
    )

    expected_direction = np.where(
        claims["value_in_paper"] > 0,
        "up",
        "down",
    )

    require(
        (
            claims["direction_in_paper"]
            == expected_direction
        ).all(),
        "Published direction inconsistent with log2FC",
    )


def read_de(path, filtered_ids):
    de = pd.read_csv(path, index_col=0)
    de.index = de.index.astype(str)

    require(
        de.index.is_unique,
        f"Duplicate DE identifiers: {path}",
    )

    require(
        set(de.index) == filtered_ids,
        f"DE gene universe differs: {path}",
    )

    required = [
        "gene_name",
        "baseMean",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]

    require(
        set(required).issubset(de.columns),
        f"Missing DE columns: {path}",
    )

    for col in ["pvalue", "padj"]:
        valid = de[col].dropna()

        require(
            valid.between(0, 1).all(),
            f"Invalid {col}: {path}",
        )

    return de[required].rename(
        columns={
            "gene_name": "my_gene_name",
            "baseMean": "my_baseMean",
            "log2FoldChange": "my_log2FC",
            "pvalue": "my_pvalue",
            "padj": "my_padj",
        }
    )


def compare_claims(claims, de, model):
    table = claims.merge(
        de,
        left_on="gene",
        right_index=True,
        how="left",
        validate="one_to_one",
    )

    table.insert(0, "model", model)

    table["found_in_my_results"] = (
        table["gene"].isin(de.index)
    )

    require(
        (
            table["found_in_my_results"]
            == table["retained"]
        ).all(),
        "DE matching inconsistent with filtering",
    )

    table["finite_lfc"] = (
        np.isfinite(table["my_log2FC"])
    )

    table["evaluable"] = (
        table["retained"]
        & table["my_padj"].notna()
        & table["finite_lfc"]
    )

    table["my_direction"] = np.select(
        [
            table["finite_lfc"]
            & (table["my_log2FC"] > 0),

            table["finite_lfc"]
            & (table["my_log2FC"] < 0),

            table["finite_lfc"]
            & (table["my_log2FC"] == 0),
        ],
        ["up", "down", "zero"],
        default="unavailable",
    )

    table["direction_agrees"] = (
        table["finite_lfc"]
        & (
            table["my_direction"]
            == table["direction_in_paper"]
        )
    )

    table["primary_significant"] = (
        table["evaluable"]
        & (table["my_padj"] < ALPHA)
    )

    table["paper_threshold_significant"] = (
        table["primary_significant"]
        & (
            table["my_log2FC"].abs()
            >= MIN_ABS_LFC
        )
    )

    table["reproduced"] = (
        table["paper_threshold_significant"]
        & table["direction_agrees"]
    )

    table["status"] = np.select(
        [
            ~table["present_raw"],
            ~table["retained"],
            ~table["evaluable"],
            ~table["paper_threshold_significant"],
            ~table["direction_agrees"],
        ],
        [
            "absent_from_raw",
            "excluded_by_filter",
            "statistics_unavailable",
            "threshold_not_met",
            "opposite_direction",
        ],
        default="reproduced",
    )

    table["lfc_difference"] = (
        table["my_log2FC"]
        - table["value_in_paper"]
    )

    table["absolute_lfc_error"] = (
        table["lfc_difference"].abs()
    )

    require(
        (
            table["reproduced"]
            == table["status"].eq("reproduced")
        ).all(),
        "Inconsistent reproduction classification",
    )

    return table


def summarize(table, model, contrast):
    published = len(table)
    retained = int(table["retained"].sum())
    evaluable = int(table["evaluable"].sum())
    reproduced = int(table["reproduced"].sum())

    finite = table.loc[table["finite_lfc"]]
    n_pairs = len(finite)

    significant = table.loc[
        table["paper_threshold_significant"]
    ]

    counts = table["status"].value_counts()

    row = {
        "model": model,
        "contrast": contrast,
        "published_claims": published,
        "unique_genes": table["gene"].nunique(),
        "present_raw": int(
            table["present_raw"].sum()
        ),
        "retained": retained,
        "evaluable": evaluable,
        "primary_significant": int(
            table["primary_significant"].sum()
        ),
        "paper_threshold_significant": int(
            table["paper_threshold_significant"].sum()
        ),
        "reproduced": reproduced,
        "retention_percent": percentage(
            retained, published
        ),
        "full_recovery_percent": percentage(
            reproduced, published
        ),
        "retained_recovery_percent": percentage(
            reproduced, retained
        ),
        "evaluable_recovery_percent": percentage(
            reproduced, evaluable
        ),
        "finite_lfc_pairs": n_pairs,
        "direction_agreement_finite_percent": percentage(
            int(finite["direction_agrees"].sum()),
            n_pairs,
        ),
        "direction_agreement_significant_percent": percentage(
            reproduced, len(significant)
        ),
        "pearson_lfc": correlation(
            finite["value_in_paper"],
            finite["my_log2FC"],
            "pearson",
        ),
        "spearman_lfc": correlation(
            finite["value_in_paper"],
            finite["my_log2FC"],
            "spearman",
        ),
        "mean_absolute_lfc_error": (
            finite["absolute_lfc_error"].mean()
        ),
        "median_signed_lfc_difference": (
            finite["lfc_difference"].median()
        ),
        "rmse_lfc": np.sqrt(
            (finite["lfc_difference"] ** 2).mean()
        ),
    }

    for status in STATUS_ORDER:
        row[f"n_{status}"] = int(
            counts.get(status, 0)
        )

    require(
        sum(
            row[f"n_{s}"]
            for s in STATUS_ORDER
        ) == published,
        "Status counts do not sum to published claims",
    )

    return row


def save_figure(fig, filename):
    fig.tight_layout()
    fig.savefig(
        OUT / filename,
        dpi=180,
        bbox_inches="tight",
    )
    plt.close(fig)


def make_figures(summary, detail, retention):
    groups = ["G1", "G2", "G3", "G4"]
    x = np.arange(4)

    # 1. Retention of published claims
    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        x,
        retention["retained"],
        label="Retained",
    )

    ax.bar(
        x,
        retention["excluded_by_filter"],
        bottom=retention["retained"],
        label="Excluded by filtering",
    )

    bottom = (
        retention["retained"]
        + retention["excluded_by_filter"]
    )

    ax.bar(
        x,
        retention["absent_raw"],
        bottom=bottom,
        label="Absent from raw counts",
    )

    ax.set_xticks(x, groups)
    ax.set_ylabel("Published gene-contrast records")
    ax.set_title("Retention of published DE claims")
    ax.legend()

    save_figure(fig, "published_claim_retention.png")

    # 2. Claim recovery by model
    fig, ax = plt.subplots(figsize=(9, 5))

    width = 0.25

    ax.bar(
        x - width,
        retention["published_claims"],
        width,
        label="Published",
    )

    for offset, model, label in [
        (0, "with_batch", "With batch"),
        (width, "without_batch", "Without batch"),
    ]:
        z = (
            summary.loc[summary["model"] == model]
            .set_index("contrast")
            .loc[CONTRASTS]
        )

        ax.bar(
            x + offset,
            z["reproduced"],
            width,
            label=label,
        )

    ax.set_xticks(x, groups)
    ax.set_ylabel("Gene-contrast records")
    ax.set_title("Published DE claim recovery")
    ax.legend()

    save_figure(fig, "published_claim_recovery.png")

    # 3. Classification of primary-model claims
    primary = (
        summary.loc[summary["model"] == "with_batch"]
        .set_index("contrast")
        .loc[CONTRASTS]
    )

    fig, ax = plt.subplots(figsize=(10, 6))

    bottom = np.zeros(4)

    for status in STATUS_ORDER:
        values = primary[f"n_{status}"].to_numpy()

        ax.bar(
            x,
            values,
            bottom=bottom,
            label=status.replace("_", " "),
        )

        bottom += values

    ax.set_xticks(x, groups)
    ax.set_ylabel("Published gene-contrast records")
    ax.set_title("Primary-model claim classification")
    ax.legend(fontsize=8)

    save_figure(fig, "primary_claim_classification.png")

    # 4 and 5. Fold-change agreement for both models
    for model in MODELS:
        fig, axes = plt.subplots(
            2, 2, figsize=(10, 9)
        )

        for ax, contrast in zip(
            axes.flat, CONTRASTS
        ):
            z = detail.loc[
                (detail["model"] == model)
                & (detail["my_contrast"] == contrast)
                & detail["finite_lfc"]
            ]

            a = z["value_in_paper"]
            b = z["my_log2FC"]

            ax.scatter(
                a, b,
                s=10,
                alpha=0.4,
            )

            if len(z):
                low = min(a.min(), b.min())
                high = max(a.max(), b.max())

                ax.plot(
                    [low, high],
                    [low, high],
                    "--",
                    color="gray",
                )

                ax.set_xlim(low, high)
                ax.set_ylim(low, high)
                ax.set_aspect("equal", adjustable="box")

            ax.set_xlabel("Published log2FC")
            ax.set_ylabel("Our log2FC")

            ax.set_title(
                f"{contrast.replace('_', ' ')} "
                f"(n={len(z)})"
            )

        fig.suptitle(
            f"Fold-change agreement: {model}"
        )

        save_figure(
            fig,
            f"fold_change_agreement_{model}.png",
        )

    # 6. Recovery using different denominators
    metrics = [
        "full_recovery_percent",
        "retained_recovery_percent",
        "evaluable_recovery_percent",
    ]

    fig, axes = plt.subplots(
        1, 3, figsize=(14, 4)
    )

    for ax, metric in zip(axes, metrics):
        for offset, model, label in [
            (-0.18, "with_batch", "With batch"),
            (0.18, "without_batch", "Without batch"),
        ]:
            z = (
                summary.loc[
                    summary["model"] == model
                ]
                .set_index("contrast")
                .loc[CONTRASTS]
            )

            ax.bar(
                x + offset,
                z[metric],
                0.36,
                label=label,
            )

        ax.set_xticks(x, groups)
        ax.set_ylim(0, 105)
        ax.set_ylabel("Recovery (%)")
        ax.set_title(
            metric.replace("_percent", "")
            .replace("_", " ")
        )

    axes[0].legend(fontsize=8)

    save_figure(fig, "recovery_denominator_comparison.png")


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    print("=" * 72)
    print("STEP 4: GENOME-WIDE PUBLISHED CLAIM COMPARISON")
    print("=" * 72)

    claims = pd.read_csv(CLAIMS_FILE)
    validate_claims(claims)

    raw = read_counts(RAW_FILE)
    filtered = read_counts(FILTERED_FILE)

    raw_ids = set(raw.index)
    filtered_ids = set(filtered.index)

    require(
        filtered_ids.issubset(raw_ids),
        "Filtered genes not contained in raw matrix",
    )

    require(
        len(raw) == 27506,
        "Unexpected raw gene count",
    )

    require(
        len(filtered) == 19258,
        "Unexpected filtered gene count",
    )

    require(
        raw.shape[1] == filtered.shape[1] == 43,
        "Unexpected sample count",
    )

    require(
        set(raw.columns) == set(filtered.columns),
        "Raw and filtered sample sets differ",
    )

    claims["present_raw"] = (
        claims["gene"].isin(raw_ids)
    )

    claims["retained"] = (
        claims["gene"].isin(filtered_ids)
    )

    claims["excluded_by_filter"] = (
        claims["present_raw"]
        & ~claims["retained"]
    )

    claims["absent_raw"] = (
        ~claims["present_raw"]
    )

    retention = (
        claims.groupby("my_contrast")
        .agg(
            published_claims=("claim_id", "size"),
            present_raw=("present_raw", "sum"),
            retained=("retained", "sum"),
            excluded_by_filter=(
                "excluded_by_filter", "sum"
            ),
            absent_raw=("absent_raw", "sum"),
        )
        .loc[CONTRASTS]
    )

    retention["retention_percent"] = (
        100 * retention["retained"]
        / retention["published_claims"]
    )

    retention.to_csv(
        OUT / "published_claim_retention.csv"
    )

    print("\n1. INPUT VALIDATION")
    print(f"Published claims: {len(claims)}")
    print(f"Unique genes: {claims['gene'].nunique()}")
    print(f"Raw genes: {len(raw)}")
    print(f"Filtered genes: {len(filtered)}")
    print("Input validation: PASS")

    print("\n2. CLAIM RETENTION")
    print(retention.to_string())

    details = []
    summaries = []

    for model in MODELS:
        for contrast in CONTRASTS:
            path = (
                DE_ROOT / model
                / f"de_{contrast}.csv"
            )

            de = read_de(path, filtered_ids)

            subset = claims.loc[
                claims["my_contrast"] == contrast
            ].copy()

            table = compare_claims(
                subset, de, model
            )

            details.append(table)

            row = summarize(
                table, model, contrast
            )

            summaries.append(row)

            table.to_csv(
                OUT / f"claims_{model}_{contrast}.csv",
                index=False,
            )

            print(
                f"{model}, {contrast}: "
                f"published={row['published_claims']}; "
                f"retained={row['retained']}; "
                f"evaluable={row['evaluable']}; "
                f"reproduced={row['reproduced']}; PASS"
            )

    detail = pd.concat(
        details, ignore_index=True
    )

    summary = pd.DataFrame(summaries)

    require(
        len(detail) == 8676,
        "Unexpected claim-model record count",
    )

    require(
        not detail.duplicated(
            ["model", "claim_id"]
        ).any(),
        "Duplicate claim-model records",
    )

    detail.to_csv(
        OUT / "all_claim_model_comparisons.csv",
        index=False,
    )

    summary.to_csv(
        OUT / "genomewide_comparison_summary.csv",
        index=False,
    )

    overall = pd.DataFrame([
        summarize(
            detail.loc[detail["model"] == model],
            model,
            "ALL_CONTRASTS",
        )
        for model in MODELS
    ])

    overall.to_csv(
        OUT / "overall_recovery_summary.csv",
        index=False,
    )

    # Compare recovery of the same claim across models.
    primary = detail.loc[
        detail["model"] == "with_batch",
        [
            "claim_id",
            "my_contrast",
            "gene",
            "status",
            "reproduced",
        ],
    ]

    sensitivity = detail.loc[
        detail["model"] == "without_batch",
        ["claim_id", "status", "reproduced"],
    ]

    paired = primary.merge(
        sensitivity,
        on="claim_id",
        suffixes=("_with_batch", "_without_batch"),
        validate="one_to_one",
    )

    paired["recovery_transition"] = np.select(
        [
            paired["reproduced_with_batch"]
            & paired["reproduced_without_batch"],

            paired["reproduced_with_batch"]
            & ~paired["reproduced_without_batch"],

            ~paired["reproduced_with_batch"]
            & paired["reproduced_without_batch"],
        ],
        [
            "both_models",
            "with_batch_only",
            "without_batch_only",
        ],
        default="neither_model",
    )

    paired.to_csv(
        OUT / "paired_model_claim_comparison.csv",
        index=False,
    )

    transitions = pd.crosstab(
        paired["my_contrast"],
        paired["recovery_transition"],
    ).reindex(
        index=CONTRASTS,
        columns=[
            "both_models",
            "with_batch_only",
            "without_batch_only",
            "neither_model",
        ],
        fill_value=0,
    )

    transitions.to_csv(
        OUT / "model_recovery_transitions.csv"
    )

    status_transitions = pd.crosstab(
        paired["status_without_batch"],
        paired["status_with_batch"],
    ).reindex(
        index=STATUS_ORDER,
        columns=STATUS_ORDER,
        fill_value=0,
    )

    status_transitions.to_csv(
        OUT / "model_status_transitions.csv"
    )

    # Validate against preliminary console results.
    expected_recovery = {
        "with_batch": [147, 108, 342, 1476],
        "without_batch": [334, 164, 601, 1829],
    }

    expected_evaluable = {
        "with_batch": [331, 274, 592, 1837],
        "without_batch": [340, 290, 616, 1869],
    }

    for model in MODELS:
        z = (
            summary.loc[summary["model"] == model]
            .set_index("contrast")
            .loc[CONTRASTS]
        )

        require(
            z["reproduced"].tolist()
            == expected_recovery[model],
            f"Preliminary recovery mismatch: {model}",
        )

        require(
            z["evaluable"].tolist()
            == expected_evaluable[model],
            f"Preliminary evaluable mismatch: {model}",
        )

    require(
        retention["retained"].sum() == 3132,
        "Preliminary retention mismatch",
    )

    require(
        len(paired) == 4338,
        "Unexpected paired comparison count",
    )

    make_figures(
        summary, detail, retention
    )

    display_columns = [
        "model",
        "contrast",
        "published_claims",
        "retained",
        "evaluable",
        "reproduced",
        "full_recovery_percent",
        "retained_recovery_percent",
        "evaluable_recovery_percent",
        "finite_lfc_pairs",
        "pearson_lfc",
        "spearman_lfc",
        "mean_absolute_lfc_error",
        "median_signed_lfc_difference",
    ]

    report = [
        "GENOME-WIDE PUBLISHED CLAIM COMPARISON",
        "=" * 72,
        "",
        "Source: Wang et al. (2019)",
        "DOI: 10.1093/hmg/ddy364",
        "Supplementary tables: S5, S6, S8, S10",
        "Criteria: padj < 0.05 and abs(log2FC) >= 2",
        "",
        "CLAIM RETENTION",
        retention.to_string(),
        "",
        "CONTRAST-SPECIFIC RESULTS",
        summary[display_columns]
        .round(6).to_string(index=False),
        "",
        "OVERALL RECOVERY",
        overall[display_columns]
        .round(6).to_string(index=False),
        "",
        "RECOVERY TRANSITIONS",
        transitions.to_string(),
        "",
        "STATUS TRANSITIONS",
        status_transitions.to_string(),
        "",
        "METHODOLOGICAL LIMITATIONS",
        "- Exact versioned Ensembl identifiers used.",
        "- No statistical model refitted.",
        "- Original filtering strategy preserved.",
        "- Batch-adjusted model remains primary.",
        "- Unadjusted model is a sensitivity analysis.",
        "- Missing statistics are not nonsignificant results.",
        "- Published claims are selected significant records.",
        "- Unreported genes are not assumed nonsignificant.",
        "- No genome-wide Jaccard or specificity inferred.",
        "- Correlations use finite paired fold changes.",
        "- Correlations do not establish numerical identity.",
        "- Overall metrics pool gene-contrast records.",
        "- Repeated genes across contrasts are not independent.",
        "- Original authors' model formula remains unverified.",
        "- Expression-defined groups limit independent validation.",
        "- S4 outlier-only comparison excluded.",
        "",
        "ALL ESSENTIAL COMPARISON CHECKS PASSED",
    ]

    report_text = "\n".join(report)

    (OUT / "genomewide_comparison_report.txt").write_text(
        report_text,
        encoding="utf-8",
    )

    print("\n" + report_text)

    print("\nOutput directory:", OUT)


if __name__ == "__main__":
    main()
