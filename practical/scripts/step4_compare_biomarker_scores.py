
"""Step 4: quantify agreement between reconstructed and deposited scores.

Uses previously reconstructed biomarker scores.
Does not refit VST or modify existing results.

Run:
    uv run python scripts/step4_compare_biomarker_scores.py
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scipy.stats import pearsonr, spearmanr, linregress

import config


SOURCE = (
    config.RESULTS
    / "step4_comparison"
    / "score_reconstruction"
    / "biomarker_score.csv"
)

OUT = (
    config.RESULTS
    / "step4_comparison"
    / "score_agreement"
)

PRIMARY = "score_minimum_shifted"
SECONDARY = "score_control_centered"

GROUPS = [1, 2, 3, 4]

COLORS = {
    1: "tab:orange",
    2: "tab:green",
    3: "tab:red",
    4: "tab:purple",
}


def require(condition, message):
    """Stop when an essential validation fails."""
    if not condition:
        raise ValueError(message)


def agreement_metrics(x, y):
    """Calculate paired score agreement metrics."""

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    require(len(x) == len(y), "Unequal paired lengths.")
    require(len(x) >= 3, "Insufficient paired observations.")
    require(np.isfinite(x).all(), "Nonfinite deposited scores.")
    require(np.isfinite(y).all(), "Nonfinite reconstructed scores.")

    difference = y - x

    mae = np.mean(np.abs(difference))
    rmse = np.sqrt(np.mean(difference ** 2))
    bias = np.mean(difference)

    sd_difference = np.std(difference, ddof=1)

    spearman = spearmanr(x, y)
    pearson = pearsonr(x, y)

    mean_x = np.mean(x)
    mean_y = np.mean(y)

    var_x = np.mean((x - mean_x) ** 2)
    var_y = np.mean((y - mean_y) ** 2)

    covariance = np.mean(
        (x - mean_x) * (y - mean_y)
    )

    denominator = (
        var_x
        + var_y
        + (mean_x - mean_y) ** 2
    )

    ccc = (
        2 * covariance / denominator
        if denominator > 0
        else np.nan
    )

    regression = linregress(x, y)

    return {
        "n_pairs": len(x),
        "deposited_mean": mean_x,
        "reconstructed_mean": mean_y,
        "spearman_rho": spearman.statistic,
        "spearman_pvalue": spearman.pvalue,
        "pearson_r": pearson.statistic,
        "pearson_pvalue": pearson.pvalue,
        "concordance_ccc": ccc,
        "mae": mae,
        "rmse": rmse,
        "mean_signed_difference": bias,
        "median_signed_difference": np.median(difference),
        "sd_difference": sd_difference,
        "lower_agreement_limit": bias - 1.96 * sd_difference,
        "upper_agreement_limit": bias + 1.96 * sd_difference,
        "minimum_difference": np.min(difference),
        "maximum_difference": np.max(difference),
        "n_overestimated": int(np.sum(difference > 0)),
        "n_underestimated": int(np.sum(difference < 0)),
        "n_equal": int(np.sum(difference == 0)),
        "regression_slope": regression.slope,
        "regression_intercept": regression.intercept,
        "regression_r_squared": regression.rvalue ** 2,
    }


def main():

    OUT.mkdir(parents=True, exist_ok=True)

    report = []

    def log(message=""):
        message = str(message)
        print(message)
        report.append(message)

    log("=" * 72)
    log("STEP 4: QUANTITATIVE BIOMARKER SCORE AGREEMENT")
    log("=" * 72)

    # ---------------------------------------------------------
    # 1. Load and validate previously reconstructed scores
    # ---------------------------------------------------------

    log("\n1. INPUT VALIDATION")

    require(SOURCE.exists(), f"Missing input: {SOURCE}")

    table = pd.read_csv(SOURCE, index_col=0)

    required_columns = [
        "condition",
        "deposited_score",
        "deposited_group",
        PRIMARY,
        SECONDARY,
    ]

    require(
        set(required_columns).issubset(table.columns),
        "Missing required score columns."
    )

    require(table.index.is_unique, "Duplicate sample IDs.")
    require(len(table) == 43, "Expected 43 samples.")

    require(
        table["condition"].isin(["Control", "FSHD"]).all(),
        "Invalid sample condition."
    )

    for column in required_columns[1:]:
        table[column] = pd.to_numeric(
            table[column],
            errors="raise"
        )

    control = table["condition"].eq("Control")
    fshd = table["condition"].eq("FSHD")

    require(control.sum() == 9, "Expected nine controls.")
    require(fshd.sum() == 34, "Expected 34 FSHD samples.")

    require(
        np.isfinite(table[[PRIMARY, SECONDARY]]).all().all(),
        "Missing or nonfinite reconstructed scores."
    )

    require(
        table.loc[control, "deposited_score"].isna().all(),
        "Unexpected deposited score in controls."
    )

    require(
        table.loc[fshd, "deposited_score"].notna().all(),
        "Missing deposited FSHD score."
    )

    require(
        table.loc[fshd, "deposited_group"].isin(GROUPS).all(),
        "Invalid deposited group."
    )

    require(
        np.isclose(table[PRIMARY].min(), 0.0),
        "Minimum-shifted score does not start at zero."
    )

    require(
        np.isclose(table.loc[control, SECONDARY].mean(), 0.0),
        "Centered control mean is not zero."
    )

    shift = table[PRIMARY] - table[SECONDARY]

    require(
        np.allclose(shift, shift.iloc[0]),
        "Score definitions differ by a nonconstant amount."
    )

    paired = table.loc[fshd].copy()

    require(
        np.isfinite(paired["deposited_score"]).all(),
        "Nonfinite deposited score."
    )

    require(
        len(paired) == 34,
        "Expected 34 paired observations."
    )

    expected_groups = {1: 10, 2: 5, 3: 13, 4: 6}

    actual_groups = (
        paired["deposited_group"]
        .astype(int)
        .value_counts()
        .to_dict()
    )

    require(
        actual_groups == expected_groups,
        "Unexpected deposited group distribution."
    )

    log(f"Total reconstructed scores: {len(table)}")
    log(f"Paired FSHD scores: {len(paired)}")
    log(f"Controls excluded from paired analysis: {control.sum()}")
    log(f"Constant score shift: {shift.iloc[0]:.9f}")
    log("Input validation: PASS")

    # ---------------------------------------------------------
    # 2. Calculate overall agreement metrics
    # ---------------------------------------------------------

    log("\n2. OVERALL SCORE AGREEMENT")

    rows = []

    for definition in [PRIMARY, SECONDARY]:

        metrics = agreement_metrics(
            paired["deposited_score"],
            paired[definition]
        )

        rows.append({
            "score_definition": definition,
            **metrics
        })

    metrics_table = pd.DataFrame(rows)

    metrics_table.to_csv(
        OUT / "score_agreement_metrics.csv",
        index=False
    )

    log(metrics_table.set_index("score_definition").T.round(8))

    primary_metrics = metrics_table.iloc[0]
    secondary_metrics = metrics_table.iloc[1]

    require(
        np.isclose(
            primary_metrics["spearman_rho"],
            secondary_metrics["spearman_rho"]
        ),
        "Spearman changed after constant score shift."
    )

    require(
        np.isclose(
            primary_metrics["pearson_r"],
            secondary_metrics["pearson_r"]
        ),
        "Pearson changed after constant score shift."
    )

    log("\nCorrelation invariance under constant shift: PASS")

    # ---------------------------------------------------------
    # 3. Sample-level differences
    # ---------------------------------------------------------

    log("\n3. SAMPLE-LEVEL DIFFERENCES")

    sample_table = paired[
        [
            "condition",
            "deposited_group",
            "deposited_score",
            PRIMARY,
            SECONDARY,
        ]
    ].copy()

    sample_table["primary_difference"] = (
        sample_table[PRIMARY]
        - sample_table["deposited_score"]
    )

    sample_table["primary_absolute_error"] = (
        sample_table["primary_difference"].abs()
    )

    sample_table["centered_difference"] = (
        sample_table[SECONDARY]
        - sample_table["deposited_score"]
    )

    sample_table["mean_paired_score"] = (
        sample_table[PRIMARY]
        + sample_table["deposited_score"]
    ) / 2

    sample_table["deposited_rank"] = (
        sample_table["deposited_score"].rank(method="average")
    )

    sample_table["reconstructed_rank"] = (
        sample_table[PRIMARY].rank(method="average")
    )

    sample_table["rank_difference"] = (
        sample_table["reconstructed_rank"]
        - sample_table["deposited_rank"]
    )

    sample_table.to_csv(
        OUT / "paired_score_comparison.csv",
        index_label="sample_id"
    )

    largest_errors = sample_table.sort_values(
        "primary_absolute_error",
        ascending=False
    ).head(5)

    largest_errors.to_csv(
        OUT / "largest_score_discrepancies.csv",
        index_label="sample_id"
    )

    log("Five largest absolute score differences:")

    log(
        largest_errors[
            [
                "deposited_group",
                "deposited_score",
                PRIMARY,
                "primary_difference",
            ]
        ].round(6).to_string()
    )

    # ---------------------------------------------------------
    # 4. Group-level agreement
    # ---------------------------------------------------------

    log("\n4. GROUP-LEVEL AGREEMENT")

    group_rows = []

    for group in GROUPS:

        part = sample_table.loc[
            sample_table["deposited_group"].eq(group)
        ]

        difference = part["primary_difference"]

        group_rows.append({
            "group": group,
            "n_pairs": len(part),
            "deposited_mean": part["deposited_score"].mean(),
            "reconstructed_mean": part[PRIMARY].mean(),
            "mean_signed_difference": difference.mean(),
            "mae": difference.abs().mean(),
            "rmse": np.sqrt(np.mean(difference ** 2)),
            "n_overestimated": int((difference > 0).sum()),
            "n_underestimated": int((difference < 0).sum()),
            "n_equal": int((difference == 0).sum()),
        })

    group_table = pd.DataFrame(group_rows)

    group_table.to_csv(
        OUT / "score_agreement_by_group.csv",
        index=False
    )

    log(group_table.round(6).to_string(index=False))

    # ---------------------------------------------------------
    # 5. Score comparison scatter plot
    # ---------------------------------------------------------

    log("\n5. GENERATING FIGURES")

    fig, ax = plt.subplots(figsize=(7, 6))

    for group in GROUPS:

        part = sample_table.loc[
            sample_table["deposited_group"].eq(group)
        ]

        ax.scatter(
            part["deposited_score"],
            part[PRIMARY],
            color=COLORS[group],
            s=48,
            alpha=0.85,
            label=f"Group {group}"
        )

    low = min(
        sample_table["deposited_score"].min(),
        sample_table[PRIMARY].min(),
        0
    )

    high = max(
        sample_table["deposited_score"].max(),
        sample_table[PRIMARY].max()
    ) * 1.05

    ax.plot(
        [low, high],
        [low, high],
        linestyle="--",
        color="black",
        label="Identity line"
    )

    grid = np.linspace(low, high, 100)

    ax.plot(
        grid,
        primary_metrics["regression_intercept"]
        + primary_metrics["regression_slope"] * grid,
        color="tab:blue",
        linewidth=1.5,
        label="Linear fit (descriptive)"
    )

    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel("Deposited GEO score")
    ax.set_ylabel("Reconstructed minimum-shifted score")

    ax.set_title(
        "Reconstructed versus deposited DUX4 score"
    )

    annotation = (
        f"n = {len(paired)}\n"
        f"Spearman = {primary_metrics['spearman_rho']:.3f}\n"
        f"Pearson = {primary_metrics['pearson_r']:.3f}\n"
        f"CCC = {primary_metrics['concordance_ccc']:.3f}"
    )

    ax.text(
        0.04, 0.96,
        annotation,
        transform=ax.transAxes,
        verticalalignment="top",
        bbox={
            "boxstyle": "round",
            "facecolor": "white",
            "alpha": 0.9
        }
    )

    ax.legend(loc="lower right", fontsize=8)

    fig.tight_layout()

    fig.savefig(
        OUT / "score_mine_vs_deposited.png",
        dpi=200
    )

    plt.close(fig)

    # ---------------------------------------------------------
    # 6. Bland-Altman difference plot
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    for group in GROUPS:

        part = sample_table.loc[
            sample_table["deposited_group"].eq(group)
        ]

        ax.scatter(
            part["mean_paired_score"],
            part["primary_difference"],
            color=COLORS[group],
            s=45,
            alpha=0.85,
            label=f"Group {group}"
        )

    ax.axhline(
        0,
        color="black",
        linestyle=":",
        label="Zero difference"
    )

    ax.axhline(
        primary_metrics["mean_signed_difference"],
        color="tab:blue",
        label="Mean difference"
    )

    ax.axhline(
        primary_metrics["lower_agreement_limit"],
        color="gray",
        linestyle="--",
        label="Mean difference ± 1.96 SD"
    )

    ax.axhline(
        primary_metrics["upper_agreement_limit"],
        color="gray",
        linestyle="--"
    )

    ax.set_xlabel(
        "Mean of deposited and reconstructed scores"
    )

    ax.set_ylabel(
        "Reconstructed minus deposited score"
    )

    ax.set_title("Bland-Altman score difference plot")

    ax.legend(fontsize=8)

    fig.tight_layout()

    fig.savefig(
        OUT / "score_bland_altman.png",
        dpi=200
    )

    plt.close(fig)

    # ---------------------------------------------------------
    # 7. Group mean comparison
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    positions = np.arange(len(GROUPS))
    width = 0.36

    ax.bar(
        positions - width / 2,
        group_table["deposited_mean"],
        width,
        label="Deposited score"
    )

    ax.bar(
        positions + width / 2,
        group_table["reconstructed_mean"],
        width,
        label="Reconstructed score"
    )

    ax.set_xticks(positions)
    ax.set_xticklabels([f"G{g}" for g in GROUPS])

    ax.set_ylabel("Mean biomarker score")
    ax.set_title("Deposited and reconstructed group means")
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        OUT / "score_group_mean_comparison.png",
        dpi=200
    )

    plt.close(fig)

    # ---------------------------------------------------------
    # 8. Sample-level rank agreement
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(6, 6))

    for group in GROUPS:

        part = sample_table.loc[
            sample_table["deposited_group"].eq(group)
        ]

        ax.scatter(
            part["deposited_rank"],
            part["reconstructed_rank"],
            color=COLORS[group],
            s=45,
            alpha=0.85,
            label=f"Group {group}"
        )

    ax.plot(
        [1, len(paired)],
        [1, len(paired)],
        linestyle="--",
        color="black"
    )

    ax.set_xlabel("Deposited score rank")
    ax.set_ylabel("Reconstructed score rank")
    ax.set_title("Sample-level score rank agreement")

    ax.set_xlim(0, len(paired) + 1)
    ax.set_ylim(0, len(paired) + 1)

    ax.set_aspect("equal", adjustable="box")
    ax.legend(fontsize=8)

    fig.tight_layout()

    fig.savefig(
        OUT / "score_rank_agreement.png",
        dpi=200
    )

    plt.close(fig)

    log("All four figures generated.")

    # ---------------------------------------------------------
    # 9. Methodological limitations
    # ---------------------------------------------------------

    log("\n6. METHODOLOGICAL LIMITATIONS")

    log("VST and rlog scores are not numerically equivalent.")
    log("Only 34 FSHD biopsies have paired deposited scores.")
    log("No missing deposited scores were imputed.")
    log("The same four biomarkers underpin both scores.")
    log("This is computational agreement, not independent validation.")
    log("Correlation does not establish absolute agreement.")
    log("The linear fit is descriptive; no score recalibration was applied.")
    log("Bland-Altman limits are descriptive.")
    log("Score-dependent bias may limit interpretation of constant limits.")
    log("Correlation p-values are nominal and unadjusted.")
    log("Biopsy-level independence has not been independently established.")
    log("No clinical associations were tested in this script.")
    log("No VST or differential expression models were refitted.")

    log("\n" + "=" * 72)
    log("ALL ESSENTIAL SCORE AGREEMENT VALIDATIONS PASSED")
    log(f"Output directory: {OUT}")
    log("=" * 72)

    (OUT / "score_agreement_report.txt").write_text(
        "\n".join(report) + "\n",
        encoding="utf-8"
    )


if __name__ == "__main__":
    main()
