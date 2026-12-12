
"""Step 3.4: Assess group sizes, missing values and batch confounding.

Generate metadata cross-tabulations, missing-value summaries,
descriptive association measures and batch distribution figures.
"""

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from scipy.stats import chi2_contingency

import config


OUT = config.RESULTS / "step3_de" / "batch_assessment"
OUT.mkdir(parents=True, exist_ok=True)

lines = []


def report(message=""):
    """Print and retain a report line."""
    message = str(message)
    print(message)
    lines.append(message)


report("=" * 65)
report("STEP 3.4: BATCH CONFOUNDING ASSESSMENT")
report("=" * 65)

# 1. Load and align metadata

counts = pd.read_csv(
    config.PROCESSED / "counts_filtered.csv",
    index_col=0,
)

meta = pd.read_csv(
    config.PROCESSED / "metadata.csv",
    index_col=0,
).loc[counts.columns].copy()

meta["condition"] = meta["condition"].astype(str)
meta["batch"] = meta["char:batch"].astype(str)

rank = pd.to_numeric(
    meta[config.GROUP_COL],
    errors="coerce",
)

meta["group"] = (
    "G" + rank.astype("Int64").astype(str)
).where(rank.notna())

meta.loc[
    meta["condition"] == config.REFERENCE_LEVEL,
    "group",
] = config.REFERENCE_LEVEL

report(f"\nTotal samples: {len(meta)}")
report(f"Filtered genes: {len(counts)}")

condition_order = ["Control", "FSHD"]
group_order = ["Control", "G1", "G2", "G3", "G4"]
batch_order = ["I", "II", "III", "IV"]

# 2. Condition by batch

report("\n1. CONDITION BY BATCH")

condition_batch = pd.crosstab(
    meta["batch"],
    meta["condition"],
).reindex(
    index=batch_order,
    columns=condition_order,
    fill_value=0,
)

report(condition_batch.to_string())

condition_batch.to_csv(
    OUT / "condition_by_batch.csv"
)

report("\nCondition by batch with totals:")

report(pd.crosstab(
    meta["batch"],
    meta["condition"],
    margins=True,
).to_string())

# 3. RNA-seq group by batch

report("\n2. RNA-SEQ GROUP BY BATCH")

group_batch = pd.crosstab(
    meta["batch"],
    meta["group"],
).reindex(
    index=batch_order,
    columns=group_order,
    fill_value=0,
)

report(group_batch.to_string())

group_batch.to_csv(
    OUT / "group_by_batch.csv"
)

report("\nRNA-seq group by batch with totals:")

report(pd.crosstab(
    meta["batch"],
    meta["group"],
    margins=True,
).to_string())

# 4. Within-batch condition proportions

report("\n3. CONDITION PERCENTAGES WITHIN EACH BATCH")

condition_percent = condition_batch.div(
    condition_batch.sum(axis=1),
    axis=0,
) * 100

report(condition_percent.round(2).to_string())

condition_percent.to_csv(
    OUT / "condition_by_batch_percent.csv",
    float_format="%.4f",
)

# 5. Identify batches with both conditions

report("\n4. CONDITION OVERLAP ACROSS BATCHES")

overlap_rows = []

for batch, row in condition_batch.iterrows():

    n_control = int(row["Control"])
    n_fshd = int(row["FSHD"])

    both = n_control > 0 and n_fshd > 0

    overlap_rows.append({
        "batch": batch,
        "Control": n_control,
        "FSHD": n_fshd,
        "both_conditions_present": both,
    })

    report(
        f"Batch {batch}: "
        f"Control={n_control}, "
        f"FSHD={n_fshd}, "
        f"both conditions present={both}"
    )

overlap = pd.DataFrame(overlap_rows)

overlap.to_csv(
    OUT / "batch_condition_overlap.csv",
    index=False,
)

report(
    "\nBatches containing both conditions: "
    f"{overlap['both_conditions_present'].sum()}"
    f"/{len(overlap)}"
)

# 6. Group representation across batches

report("\n5. RNA-SEQ GROUP REPRESENTATION")

group_rows = []

for group in group_order:

    present = group_batch.index[
        group_batch[group] > 0
    ].tolist()

    absent = group_batch.index[
        group_batch[group] == 0
    ].tolist()

    shared_with_control = group_batch.index[
        (group_batch[group] > 0)
        & (group_batch["Control"] > 0)
    ].tolist()

    group_rows.append({
        "group": group,
        "n_samples": int(group_batch[group].sum()),
        "n_batches": len(present),
        "batches_present": ";".join(present),
        "batches_absent": ";".join(absent),
        "batches_shared_with_control":
            ";".join(shared_with_control),
    })

    report(
        f"{group}: "
        f"n={group_batch[group].sum()}, "
        f"present in batches {present}, "
        f"shared with controls={shared_with_control}"
    )

pd.DataFrame(group_rows).to_csv(
    OUT / "group_batch_representation.csv",
    index=False,
)

# 7. Missing metadata values

report("\n6. METADATA COMPLETENESS")

variables = list(dict.fromkeys(
    ["condition", "char:batch"]
    + config.TECHNICAL_VARS
    + config.BIOLOGICAL_VARS
    + config.PATHOLOGY_VARS
))

missing_rows = []

for variable in variables:

    if variable not in meta.columns:
        report(f"{variable}: column absent")
        continue

    values = meta[variable]

    missing = (
        values.isna()
        | values.astype("string").str.strip().eq("")
    ).fillna(True)

    control_mask = meta["condition"].eq("Control")
    fshd_mask = meta["condition"].eq("FSHD")

    n_missing = int(missing.sum())

    missing_rows.append({
        "variable": variable,
        "total_samples": len(meta),
        "non_missing": int((~missing).sum()),
        "missing": n_missing,
        "missing_percent": 100 * n_missing / len(meta),
        "missing_control":
            int((missing & control_mask).sum()),
        "missing_FSHD":
            int((missing & fshd_mask).sum()),
        "unique_non_missing":
            int(values[~missing].nunique()),
    })

missing_summary = pd.DataFrame(missing_rows)

report(missing_summary.round(2).to_string(index=False))

missing_summary.to_csv(
    OUT / "covariate_missingness.csv",
    index=False,
    float_format="%.4f",
)

# 8. Descriptive association between batch and groups

report("\n7. DESCRIPTIVE BATCH ASSOCIATION")

association_rows = []

for label, table in [
    ("batch_vs_condition", condition_batch),
    ("batch_vs_group", group_batch),
]:

    chi2, pvalue, dof, expected = chi2_contingency(
        table,
        correction=False,
    )

    n = table.to_numpy().sum()
    r, c = table.shape

    cramers_v = np.sqrt(
        chi2 / (n * min(r - 1, c - 1))
    )

    small_cells = int((expected < 5).sum())
    small_percent = 100 * small_cells / expected.size

    association_rows.append({
        "comparison": label,
        "chi_square": chi2,
        "degrees_of_freedom": dof,
        "asymptotic_pvalue": pvalue,
        "cramers_v": cramers_v,
        "expected_cells_below_5": small_cells,
        "percent_expected_cells_below_5": small_percent,
    })

    report(f"\n{label}")
    report(f"Chi-square statistic: {chi2:.4f}")
    report(f"Cramer's V: {cramers_v:.4f}")
    report(f"Asymptotic p-value: {pvalue:.6g}")
    report(
        f"Expected cells below 5: "
        f"{small_cells}/{expected.size}"
        f" ({small_percent:.2f}%)"
    )

report(
    "\nInterpretation caution: sparse contingency tables "
    "can make asymptotic chi-square p-values unreliable. "
    "Use the cross-tabulations and Cramer's V descriptively."
)

pd.DataFrame(association_rows).to_csv(
    OUT / "batch_association.csv",
    index=False,
    float_format="%.8g",
)

# 9. Plot batch distributions

report("\n8. GENERATING FIGURES")

fig, ax = plt.subplots(figsize=(8, 5))

condition_batch.plot(
    kind="bar",
    stacked=True,
    ax=ax,
    color=["steelblue", "indianred"],
)

ax.set_xlabel("Sequencing batch")
ax.set_ylabel("Number of samples")
ax.set_title("Disease condition by sequencing batch")
ax.tick_params(axis="x", rotation=0)
ax.legend(title="Condition")

fig.tight_layout()
fig.savefig(
    OUT / "condition_by_batch.png",
    dpi=200,
)
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))

group_batch.plot(
    kind="bar",
    stacked=True,
    ax=ax,
    colormap="tab10",
)

ax.set_xlabel("Sequencing batch")
ax.set_ylabel("Number of samples")
ax.set_title("RNA-seq groups by sequencing batch")
ax.tick_params(axis="x", rotation=0)
ax.legend(title="RNA-seq group")

fig.tight_layout()
fig.savefig(
    OUT / "group_by_batch.png",
    dpi=200,
)
plt.close(fig)

# 10. Plot missing metadata

fig, ax = plt.subplots(figsize=(9, 7))

plot_data = missing_summary.set_index("variable")

plot_data[
    ["missing_control", "missing_FSHD"]
].plot(
    kind="barh",
    stacked=True,
    ax=ax,
    color=["steelblue", "indianred"],
)

ax.set_xlabel("Number of samples with missing values")
ax.set_ylabel("Metadata variable")
ax.set_title("Metadata missingness by disease condition")
ax.legend(["Control", "FSHD"])

fig.tight_layout()
fig.savefig(
    OUT / "covariate_missingness.png",
    dpi=200,
)
plt.close(fig)

# 11. Save complete assessment report

report("\n9. ASSESSMENT COMPLETED")
report("No samples or genes were removed.")
report("No differential expression model was fitted.")
report("Statistical design rank will be checked in Step 3.5.")
report(f"\nResults saved in:\n{OUT}")

(OUT / "batch_assessment_report.txt").write_text(
    "\n".join(lines) + "\n",
    encoding="utf-8",
)
