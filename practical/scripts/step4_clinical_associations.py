
"""Compare reconstructed DUX4 scores with MRI and pathology measurements."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
from scipy.stats import false_discovery_control


# ============================================================
# 1. CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

INPUT = (
    ROOT / "results" / "step4_comparison"
    / "score_reconstruction" / "biomarker_score.csv"
)

OUT = (
    ROOT / "results" / "step4_comparison"
    / "clinical_associations"
)

OUT.mkdir(parents=True, exist_ok=True)

ALPHA = 0.05

SCORES = {
    "Deposited": "deposited_score",
    "Reconstructed": "score_minimum_shifted",
}

CLINICAL = {
    "STIR rating": "char:stir",
    "T1 rating": "char:t1",
    "Pathology score": "char:path.score",
    "Fat fraction": "char:fat.fraction",
    "Active pathology": "char:active",
    "Inflammation": "char:inflam",
}

PAPER_CORRELATIONS = {
    "STIR rating": 0.61,
    "T1 rating": 0.49,
    "Pathology score": 0.63,
    "Fat fraction": 0.34,
}

GROUP_COLORS = {
    1: "tab:orange",
    2: "tab:green",
    3: "tab:red",
    4: "tab:purple",
}

report = []


def log(message=""):
    print(message)
    report.append(str(message))


# ============================================================
# 2. LOAD AND VALIDATE INPUT
# ============================================================

log("=" * 72)
log("STEP 4: CLINICAL ASSOCIATIONS")
log("=" * 72)

data = pd.read_csv(INPUT, index_col=0)

assert data.index.is_unique, "Duplicate sample identifiers."
assert len(data) == 43, "Unexpected total sample count."

required = [
    "condition",
    "deposited_group",
    "any_biomarker_above_2",
    "score_control_centered",
    *SCORES.values(),
    *CLINICAL.values(),
]

missing_columns = set(required) - set(data.columns)

assert not missing_columns, (
    f"Missing required columns: {missing_columns}"
)

x = data.loc[data["condition"] == "FSHD"].copy()

assert len(x) == 34, "Expected 34 FSHD biopsies."
assert (data["condition"] == "Control").sum() == 9

numeric_columns = [
    "deposited_group",
    "score_control_centered",
    *SCORES.values(),
    *CLINICAL.values(),
]

for col in numeric_columns:
    x[col] = pd.to_numeric(x[col], errors="raise")

    observed = x[col].dropna()

    assert np.isfinite(observed).all(), (
        f"Non-finite values in {col}"
    )

assert x[list(SCORES.values())].notna().all().all()
assert x["deposited_group"].isin([1, 2, 3, 4]).all()
assert x["char:stir"].isin([0, 1, 2, 3, 4]).all()
assert x["char:t1"].isin([0, 1, 2, 3, 4, 5]).all()

assert x["char:fat.fraction"].dropna().between(0, 1).all()
assert x["char:path.score"].dropna().between(0, 12).all()

for col in ["char:active", "char:inflam"]:
    assert x[col].dropna().isin([0, 1, 2, 3]).all()

threshold_values = (
    x["any_biomarker_above_2"]
    .astype(str)
    .str.strip()
    .str.lower()
)

assert threshold_values.isin(
    ["true", "false", "1", "0"]
).all()

x["reconstructed_positive"] = threshold_values.isin(
    ["true", "1"]
)

x["deposited_positive"] = x["deposited_group"].isin(
    [2, 3, 4]
)

log("\n1. INPUT VALIDATION")
log(f"Total biopsies: {len(data)}")
log(f"FSHD biopsies: {len(x)}")
log("Input validation: PASS")


# ============================================================
# 3. MRI CLASSIFICATION
# ============================================================

x["mri_category"] = np.select(
    [
        x["char:stir"] > 0,
        (x["char:stir"] == 0) & (x["char:t1"] == 0),
        (x["char:stir"] == 0) & (x["char:t1"] > 0),
    ],
    [
        "STIR-positive",
        "MRI-normal",
        "T1-positive only",
    ],
    default="Unclassified",
)

assert not (x["mri_category"] == "Unclassified").any()

mri_counts = x["mri_category"].value_counts()

assert mri_counts.get("MRI-normal", 0) == 10
assert mri_counts.get("STIR-positive", 0) == 23
assert mri_counts.get("T1-positive only", 0) == 1

log("\n2. MRI CLASSIFICATION")
log(mri_counts.to_string())

pd.crosstab(
    x["char:stir"],
    x["char:t1"],
    margins=True,
).to_csv(OUT / "stir_by_t1.csv")

x.to_csv(
    OUT / "clinical_analysis_dataset.csv",
    float_format="%.10g",
)

availability = pd.DataFrame({
    "available": x[numeric_columns].notna().sum(),
    "missing": x[numeric_columns].isna().sum(),
})

availability.to_csv(
    OUT / "clinical_variable_availability.csv"
)

log("\nClinical variable availability:")
log(availability.to_string())


# ============================================================
# 4. BIOMARKER POSITIVITY
# ============================================================

positivity_rows = []

for subset_name, subset in {
    "All FSHD": x,
    "STIR-positive": x.loc[x["char:stir"] > 0],
    "STIR-negative": x.loc[x["char:stir"] == 0],
    "MRI-normal": x.loc[
        x["mri_category"] == "MRI-normal"
    ],
}.items():

    for definition in [
        "deposited_positive",
        "reconstructed_positive",
    ]:

        n = len(subset)
        positive = int(subset[definition].sum())

        positivity_rows.append({
            "subset": subset_name,
            "definition": definition,
            "n_biopsies": n,
            "n_positive": positive,
            "percentage_positive": (
                100 * positive / n if n else np.nan
            ),
        })

positivity = pd.DataFrame(positivity_rows)

positivity.to_csv(
    OUT / "biomarker_positivity.csv",
    index=False,
    float_format="%.10g",
)

log("\n3. BIOMARKER POSITIVITY")
log(positivity.to_string(index=False))

pd.crosstab(
    x["deposited_group"],
    x["reconstructed_positive"],
    margins=True,
).to_csv(
    OUT / "threshold_by_deposited_group.csv"
)


# ============================================================
# 5. SPEARMAN CORRELATIONS
# ============================================================

correlation_rows = []

for score_name, score_col in SCORES.items():

    for clinical_name, clinical_col in CLINICAL.items():

        pair = x[[score_col, clinical_col]].dropna()

        assert len(pair) >= 3
        assert pair[score_col].nunique() > 1
        assert pair[clinical_col].nunique() > 1

        rho, pvalue = spearmanr(
            pair[score_col],
            pair[clinical_col],
        )

        paper_rho = PAPER_CORRELATIONS.get(
            clinical_name, np.nan
        )

        correlation_rows.append({
            "score": score_name,
            "clinical_variable": clinical_name,
            "n_pairs": len(pair),
            "spearman_rho": rho,
            "pvalue": pvalue,
            "paper_rho": paper_rho,
            "difference_from_paper": rho - paper_rho,
        })

correlations = pd.DataFrame(correlation_rows)

# One declared family containing all 12 score-clinical tests.
correlations["padj_bh"] = false_discovery_control(
    correlations["pvalue"].to_numpy(),
    method="bh",
)

correlations["significant_bh"] = (
    correlations["padj_bh"] < ALPHA
)

assert len(correlations) == 12

correlations.to_csv(
    OUT / "clinical_correlations.csv",
    index=False,
    float_format="%.10g",
)

log("\n4. CLINICAL CORRELATIONS")
log("BH correction family: 12 correlations")
log(correlations.to_string(
    index=False,
    float_format=lambda v: f"{v:.6g}",
))


# ============================================================
# 6. MRI-NORMAL VERSUS STIR-POSITIVE
# ============================================================

mri_summary_rows = []
mri_test_rows = []

for score_name, score_col in SCORES.items():

    normal = x.loc[
        x["mri_category"] == "MRI-normal",
        score_col,
    ].dropna()

    positive = x.loc[
        x["mri_category"] == "STIR-positive",
        score_col,
    ].dropna()

    for category, values in {
        "MRI-normal": normal,
        "STIR-positive": positive,
    }.items():

        mri_summary_rows.append({
            "score": score_name,
            "mri_category": category,
            "n": len(values),
            "mean": values.mean(),
            "sd": values.std(ddof=1),
            "median": values.median(),
            "q1": values.quantile(0.25),
            "q3": values.quantile(0.75),
            "minimum": values.min(),
            "maximum": values.max(),
        })

    u, pvalue = mannwhitneyu(
        positive,
        normal,
        alternative="two-sided",
        method="asymptotic",
    )

    mri_test_rows.append({
        "score": score_name,
        "n_normal": len(normal),
        "n_stir_positive": len(positive),
        "mean_difference": (
            positive.mean() - normal.mean()
        ),
        "mann_whitney_u": u,
        "rank_biserial_correlation": (
            2 * u / (len(positive) * len(normal)) - 1
        ),
        "pvalue": pvalue,
    })

mri_summary = pd.DataFrame(mri_summary_rows)
mri_tests = pd.DataFrame(mri_test_rows)

# Separate family of two MRI group-comparison tests.
mri_tests["padj_bh"] = false_discovery_control(
    mri_tests["pvalue"].to_numpy(),
    method="bh",
)

mri_summary.to_csv(
    OUT / "mri_score_summary.csv",
    index=False,
    float_format="%.10g",
)

mri_tests.to_csv(
    OUT / "mri_group_comparison_tests.csv",
    index=False,
    float_format="%.10g",
)

log("\n5. MRI SCORE COMPARISON")
log(mri_summary.to_string(index=False))
log("\nMann-Whitney U tests:")
log(mri_tests.to_string(index=False))


# ============================================================
# 7. SENSITIVITY ANALYSIS: SAMPLE 32-0016
# ============================================================

assert "32-0016" in x.index

sample = x.loc["32-0016"]

assert sample["char:stir"] > 0
assert not sample["deposited_positive"]

log("\n6. SENSITIVITY ANALYSIS")
log("Sample temporarily excluded: 32-0016")
log(sample[[
    "deposited_group",
    "char:stir",
    "char:t1",
    "char:fat.fraction",
    "deposited_score",
    "score_minimum_shifted",
    "reconstructed_positive",
]].to_string())

reduced = x.drop(index="32-0016")

sensitivity_rows = []

for analysis_name, subset in {
    "All FSHD biopsies": x,
    "Without 32-0016": reduced,
}.items():

    stir_positive = subset.loc[
        subset["char:stir"] > 0
    ]

    for definition in [
        "deposited_positive",
        "reconstructed_positive",
    ]:

        n = len(stir_positive)
        positive = int(
            stir_positive[definition].sum()
        )

        sensitivity_rows.append({
            "analysis": analysis_name,
            "definition": definition,
            "n_stir_positive": n,
            "n_biomarker_positive": positive,
            "percentage_positive": 100 * positive / n,
        })

sensitivity = pd.DataFrame(sensitivity_rows)

sensitivity.to_csv(
    OUT / "stir_outlier_sensitivity.csv",
    index=False,
    float_format="%.10g",
)

log(sensitivity.to_string(index=False))

sensitivity_corr_rows = []

for score_name, score_col in SCORES.items():

    for clinical_name, clinical_col in CLINICAL.items():

        for analysis_name, subset in {
            "All FSHD biopsies": x,
            "Without 32-0016": reduced,
        }.items():

            pair = subset[
                [score_col, clinical_col]
            ].dropna()

            rho, pvalue = spearmanr(
                pair[score_col],
                pair[clinical_col],
            )

            sensitivity_corr_rows.append({
                "analysis": analysis_name,
                "score": score_name,
                "clinical_variable": clinical_name,
                "n_pairs": len(pair),
                "spearman_rho": rho,
                "nominal_pvalue": pvalue,
            })

pd.DataFrame(sensitivity_corr_rows).to_csv(
    OUT / "clinical_correlation_sensitivity.csv",
    index=False,
    float_format="%.10g",
)


# ============================================================
# 8. FIGURE 2 REPRODUCTION
# ============================================================

rng = np.random.default_rng(42)

categories = ["MRI-normal", "STIR-positive"]

fig, axes = plt.subplots(
    1, 2, figsize=(11, 6), sharey=True
)

for ax, (score_name, score_col) in zip(
    axes, SCORES.items()
):

    values = [
        x.loc[
            x["mri_category"] == category,
            score_col,
        ].dropna().to_numpy()
        for category in categories
    ]

    ax.boxplot(
        values,
        positions=[1, 2],
        widths=0.45,
        showfliers=False,
        showmeans=True,
    )

    for position, vals in enumerate(values, start=1):

        jitter = rng.uniform(
            -0.10, 0.10, size=len(vals)
        )

        ax.scatter(
            position + jitter,
            vals,
            alpha=0.75,
            s=35,
        )

    ax.set_xticks(
        [1, 2],
        [
            f"MRI-normal\n(n={len(values[0])})",
            f"STIR-positive\n(n={len(values[1])})",
        ],
    )

    ax.set_title(score_name)
    ax.set_ylabel("DUX4 biomarker score")

fig.suptitle(
    "DUX4 biomarker scores by MRI category"
)

fig.tight_layout()

fig.savefig(
    OUT / "score_by_mri_category.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)


# ============================================================
# 9. CLINICAL ASSOCIATION FIGURES
# ============================================================

plot_variables = {
    "STIR rating": (
        "char:stir", "score_vs_stir.png"
    ),
    "Pathology score": (
        "char:path.score", "score_vs_pathology.png"
    ),
    "T1 rating": (
        "char:t1", "score_vs_t1.png"
    ),
    "Fat fraction": (
        "char:fat.fraction", "score_vs_fat_fraction.png"
    ),
}

for clinical_name, (
    clinical_col, filename
) in plot_variables.items():

    fig, axes = plt.subplots(
        1, 2, figsize=(11, 5), sharey=True
    )

    for ax, (score_name, score_col) in zip(
        axes, SCORES.items()
    ):

        pair = x[[
            clinical_col,
            score_col,
            "deposited_group",
        ]].dropna()

        for group, color in GROUP_COLORS.items():

            group_data = pair.loc[
                pair["deposited_group"] == group
            ]

            ax.scatter(
                group_data[clinical_col],
                group_data[score_col],
                color=color,
                alpha=0.8,
                s=45,
                label=f"Group {group}",
            )

        result = correlations.loc[
            (correlations["score"] == score_name)
            & (
                correlations["clinical_variable"]
                == clinical_name
            )
        ].iloc[0]

        ax.text(
            0.04, 0.96,
            f"n = {int(result['n_pairs'])}\n"
            f"Spearman = {result['spearman_rho']:.3f}\n"
            f"BH p = {result['padj_bh']:.3g}",
            transform=ax.transAxes,
            va="top",
            bbox={
                "facecolor": "white",
                "alpha": 0.85,
            },
        )

        ax.set_title(score_name)
        ax.set_xlabel(clinical_name)
        ax.set_ylabel("DUX4 biomarker score")

    handles, labels = axes[1].get_legend_handles_labels()

    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=4,
    )

    fig.suptitle(
        f"DUX4 biomarker score versus {clinical_name}"
    )

    fig.tight_layout(rect=[0, 0.08, 1, 0.95])

    fig.savefig(
        OUT / filename,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


# ============================================================
# 10. CORRELATION SUMMARY FIGURE
# ============================================================

fig, ax = plt.subplots(figsize=(10, 6))

positions = np.arange(len(CLINICAL))
width = 0.35

for offset, score_name in [
    (-width / 2, "Deposited"),
    (width / 2, "Reconstructed"),
]:

    values = (
        correlations.loc[
            correlations["score"] == score_name
        ]
        .set_index("clinical_variable")
        .loc[list(CLINICAL), "spearman_rho"]
    )

    ax.bar(
        positions + offset,
        values,
        width=width,
        label=score_name,
    )

ax.axhline(0, color="black", linewidth=0.8)

ax.set_xticks(
    positions,
    list(CLINICAL),
    rotation=25,
    ha="right",
)

ax.set_ylim(-1, 1)
ax.set_ylabel("Spearman correlation")
ax.set_title("Clinical association comparison")
ax.legend()

fig.tight_layout()

fig.savefig(
    OUT / "clinical_correlation_comparison.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)


# ============================================================
# 11. BIOMARKER POSITIVITY FIGURE
# ============================================================

fig, ax = plt.subplots(figsize=(8, 5))

subsets = ["All FSHD", "STIR-positive"]
positions = np.arange(len(subsets))

for offset, definition, label in [
    (
        -width / 2,
        "deposited_positive",
        "Deposited groups 2-4",
    ),
    (
        width / 2,
        "reconstructed_positive",
        "Reconstructed VST threshold",
    ),
]:

    values = (
        positivity.loc[
            positivity["definition"] == definition
        ]
        .set_index("subset")
        .loc[subsets, "percentage_positive"]
    )

    bars = ax.bar(
        positions + offset,
        values,
        width=width,
        label=label,
    )

    ax.bar_label(
        bars,
        fmt="%.1f%%",
        padding=3,
    )

ax.set_xticks(positions, subsets)
ax.set_ylim(0, 110)
ax.set_ylabel("Biomarker-positive biopsies (%)")
ax.set_title("Biomarker positivity by definition")
ax.legend()

fig.tight_layout()

fig.savefig(
    OUT / "biomarker_positivity_comparison.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)


# ============================================================
# 12. FINAL VALIDATION AND LIMITATIONS
# ============================================================

assert len(x) == 34
assert len(reduced) == 33
assert int(x["deposited_positive"].sum()) == 24
assert int(x["reconstructed_positive"].sum()) == 20

stir_positive = x.loc[x["char:stir"] > 0]

assert len(stir_positive) == 23
assert int(stir_positive["deposited_positive"].sum()) == 20
assert int(stir_positive["reconstructed_positive"].sum()) == 18

log("\n7. METHODOLOGICAL LIMITATIONS")

limitations = [
    "VST is an approximation to the published rlog.",
    "Deposited groups were not independently reconstructed.",
    "The VST threshold is not equivalent to deposited groups.",
    "Missing clinical measurements were not imputed.",
    "Pairwise complete observations were used.",
    "One T1-positive-only biopsy was excluded from the MRI group comparison.",
    "All available FSHD biopsies were retained in primary correlations.",
    "Sample 32-0016 was removed only for sensitivity analysis.",
    "BH correction was applied to 12 primary clinical correlations.",
    "The two MRI comparison tests form a separate BH family.",
    "Sensitivity-analysis p-values are nominal and exploratory.",
    "Mann-Whitney U tests compare distributions, not specifically means.",
    "The exact published MRI group-comparison test is not established.",
    "Correlations are unadjusted for potential confounders.",
    "Biopsy-level independence has not been independently established.",
    "Cross-sectional associations do not establish causality.",
    "No score recalibration or threshold optimization was performed.",
    "No VST or differential expression models were refitted.",
]

for item in limitations:
    log("- " + item)

log("\n" + "=" * 72)
log("ALL ESSENTIAL CLINICAL VALIDATION CHECKS PASSED")
log(f"Output directory: {OUT}")
log("=" * 72)

(OUT / "clinical_association_report.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8",
)
