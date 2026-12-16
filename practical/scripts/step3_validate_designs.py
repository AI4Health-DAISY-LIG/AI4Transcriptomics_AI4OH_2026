
"""Step 3.5: Validate candidate statistical designs.

Evaluate design matrix dimensions, numerical rank,
residual degrees of freedom and numerical conditioning
before fitting PyDESeq2 differential expression models.
"""

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from formulaic import model_matrix

import config


OUT = config.RESULTS / "step3_de" / "design_validation"
OUT.mkdir(parents=True, exist_ok=True)

lines = []


def report(message=""):
    """Print and retain a report line."""
    message = str(message)
    print(message)
    lines.append(message)


report("=" * 65)
report("STEP 3.5: STATISTICAL DESIGN VALIDATION")
report("=" * 65)

# 1. Load and align input data

counts = pd.read_csv(
    config.PROCESSED / "counts_filtered.csv",
    index_col=0,
)

meta = pd.read_csv(
    config.PROCESSED / "metadata.csv",
    index_col=0,
).loc[counts.columns].copy()

assert counts.columns.equals(meta.index)
assert counts.shape == (19258, 43)
assert meta.index.is_unique

report("\n1. INPUT DATA")
report(f"Samples: {len(meta)}")
report(f"Filtered genes: {len(counts)}")

# 2. Prepare metadata variables

report("\n2. METADATA PREPARATION")

assert meta["condition"].notna().all()
assert meta["char:batch"].notna().all()

meta["condition"] = pd.Categorical(
    meta["condition"],
    categories=["Control", "FSHD"],
)

meta["batch"] = pd.Categorical(
    meta["char:batch"],
    categories=["I", "II", "III", "IV"],
)

rank = pd.to_numeric(
    meta[config.GROUP_COL],
    errors="coerce",
)

fshd_mask = meta["condition"].eq("FSHD")

assert rank[fshd_mask].isin([1, 2, 3, 4]).all()

group = (
    "G" + rank.astype("Int64").astype(str)
).where(rank.notna())

group.loc[
    meta["condition"].eq("Control")
] = "Control"

meta["group"] = pd.Categorical(
    group,
    categories=["Control", "G1", "G2", "G3", "G4"],
)

assert meta[
    ["condition", "batch", "group"]
].notna().all().all()

report("\nCondition distribution:")
report(meta["condition"].value_counts().to_string())

report("\nBatch distribution:")
report(meta["batch"].value_counts().to_string())

report("\nRNA-seq group distribution:")
report(meta["group"].value_counts().to_string())

# Save only the metadata needed for design validation

meta[
    ["condition", "batch", "group"]
].to_csv(
    OUT / "design_metadata.csv",
    index_label="sample_id",
)

# 3. Define candidate statistical models

models = [
    {
        "model": "M1",
        "name": "condition_without_batch",
        "formula": "~ condition",
        "expected_columns": 2,
    },
    {
        "model": "M2",
        "name": "condition_with_batch",
        "formula": "~ batch + condition",
        "expected_columns": 5,
    },
    {
        "model": "M3",
        "name": "group_without_batch",
        "formula": "~ group",
        "expected_columns": 5,
    },
    {
        "model": "M4",
        "name": "group_with_batch",
        "formula": "~ batch + group",
        "expected_columns": 8,
    },
]

summary_rows = []
singular_rows = []

# 4. Construct and evaluate each design matrix

report("\n3. CANDIDATE DESIGN MATRICES")

for model in models:

    model_id = model["model"]
    name = model["name"]
    formula = model["formula"]

    report("\n" + "-" * 65)
    report(f"{model_id}: {name}")
    report(f"Formula: {formula}")

    matrix = model_matrix(
        formula,
        meta,
        output="pandas",
        na_action="raise",
    )

    X = pd.DataFrame(matrix)

    assert X.index.equals(meta.index)

    values = X.to_numpy(dtype=float)

    n_samples, n_columns = values.shape

    matrix_rank = int(
        np.linalg.matrix_rank(values)
    )

    singular_values = np.linalg.svd(
        values,
        compute_uv=False,
    )

    condition_number = float(
        np.linalg.cond(values)
    )

    full_rank = matrix_rank == n_columns

    residual_df = n_samples - matrix_rank

    correct_dimensions = (
        n_samples == 43
        and n_columns == model["expected_columns"]
    )

    passed = (
        full_rank
        and correct_dimensions
        and residual_df > 0
        and np.isfinite(condition_number)
    )

    report(f"Design matrix shape: {X.shape}")
    report(f"Number of coefficients: {n_columns}")
    report(f"Numerical rank: {matrix_rank}")
    report(f"Full column rank: {full_rank}")
    report(f"Residual degrees of freedom: {residual_df}")
    report(f"Condition number: {condition_number:.6f}")

    report("\nDesign matrix columns:")

    for column in X.columns:
        report(f"  {column}")

    report("\nSingular values:")
    report(
        np.array2string(
            singular_values,
            precision=6,
        )
    )

    report(
        "Validation status: "
        + ("PASS" if passed else "FAIL")
    )

    summary_rows.append({
        "model": model_id,
        "name": name,
        "formula": formula,
        "n_samples": n_samples,
        "n_coefficients": n_columns,
        "expected_coefficients":
            model["expected_columns"],
        "matrix_rank": matrix_rank,
        "full_column_rank": full_rank,
        "residual_degrees_of_freedom": residual_df,
        "condition_number": condition_number,
        "minimum_singular_value":
            float(singular_values.min()),
        "maximum_singular_value":
            float(singular_values.max()),
        "status": "PASS" if passed else "FAIL",
    })

    for i, value in enumerate(
        singular_values,
        start=1,
    ):
        singular_rows.append({
            "model": model_id,
            "singular_value_index": i,
            "singular_value": float(value),
        })

    # Save the complete design matrix

    X.to_csv(
        OUT / f"design_matrix_{model_id}.csv",
        index_label="sample_id",
    )

    # Plot design matrix

    fig, ax = plt.subplots(figsize=(10, 9))

    image = ax.imshow(
        values,
        aspect="auto",
        cmap="Blues",
        vmin=0,
        vmax=1,
        interpolation="nearest",
    )

    ax.set_xticks(
        np.arange(n_columns)
    )

    ax.set_xticklabels(
        X.columns,
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(n_samples)
    )

    ax.set_yticklabels(
        X.index,
        fontsize=6,
    )

    ax.set_xlabel("Model coefficients")
    ax.set_ylabel("Samples")

    ax.set_title(
        f"{model_id}: {formula}\n"
        f"Rank = {matrix_rank}/{n_columns}; "
        f"Residual df = {residual_df}"
    )

    fig.colorbar(
        image,
        ax=ax,
        label="Design matrix value",
        ticks=[0, 1],
    )

    fig.tight_layout()

    fig.savefig(
        OUT / f"design_matrix_{model_id}.png",
        dpi=200,
    )

    plt.close(fig)

# 5. Save model validation summaries

summary = pd.DataFrame(summary_rows)

summary.to_csv(
    OUT / "design_validation_summary.csv",
    index=False,
    float_format="%.8g",
)

pd.DataFrame(singular_rows).to_csv(
    OUT / "design_singular_values.csv",
    index=False,
    float_format="%.8g",
)

report("\n4. MODEL VALIDATION SUMMARY")

report(
    summary[
        [
            "model",
            "formula",
            "n_samples",
            "n_coefficients",
            "matrix_rank",
            "residual_degrees_of_freedom",
            "condition_number",
            "status",
        ]
    ].round(4).to_string(index=False)
)

# 6. Compare model condition numbers

fig, ax = plt.subplots(figsize=(8, 5))

bars = ax.bar(
    summary["model"],
    summary["condition_number"],
    color="steelblue",
)

for bar, value in zip(
    bars,
    summary["condition_number"],
):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        bar.get_height(),
        f"{value:.2f}",
        ha="center",
        va="bottom",
    )

ax.set_xlabel("Candidate statistical model")
ax.set_ylabel("Design matrix condition number")
ax.set_title("Numerical conditioning of candidate designs")

ax.set_ylim(
    0,
    summary["condition_number"].max() * 1.2,
)

fig.tight_layout()

fig.savefig(
    OUT / "design_condition_numbers.png",
    dpi=200,
)

plt.close(fig)

# 7. Final validation status

n_pass = int(
    summary["status"].eq("PASS").sum()
)

n_fail = int(
    summary["status"].eq("FAIL").sum()
)

report("\n5. FINAL VALIDATION STATUS")
report(f"Candidate models: {len(summary)}")
report(f"Passed models: {n_pass}")
report(f"Failed models: {n_fail}")

if n_fail == 0:
    report("OVERALL STATUS: PASS")
    report("All candidate design matrices are full rank.")
else:
    report("OVERALL STATUS: FAIL")
    report("Investigate failed designs before model fitting.")

report("\nInterpretation notes:")
report(
    "Full rank establishes mathematical identifiability "
    "of the specified design coefficients."
)

report(
    "It does not establish absence of confounding, "
    "adequate statistical power or good model fit."
)

report(
    "Condition numbers depend on variable coding "
    "and should be interpreted comparatively."
)

report("No samples or genes were removed.")
report("No differential expression model was fitted.")

report(f"\nResults saved in:\n{OUT}")

(OUT / "design_validation_report.txt").write_text(
    "\n".join(lines) + "\n",
    encoding="utf-8",
)

if n_fail:
    raise SystemExit(1)
