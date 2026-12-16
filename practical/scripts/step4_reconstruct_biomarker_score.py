
"""Step 4: reconstruct the four-gene FSHD biomarker score.

Use PyDESeq2 VST as an approximation to the published DESeq2 rlog.
Preserve control-centered and minimum-shifted composite scores.

Run:
    uv run python scripts/step4_reconstruct_biomarker_score.py
"""

from __future__ import annotations

import csv
import gzip
import time

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pydeseq2

from pydeseq2.dds import DeseqDataSet

import config


OUT = config.RESULTS / "step4_comparison" / "score_reconstruction"

N_CPUS = 2
FIT_TYPE = "parametric"
SIZE_FACTOR_METHOD = "ratio"
EXPRESSION_THRESHOLD = 2.0

EXPECTED_BIOMARKERS = {
    "LEUTX": "ENSG00000213921.6",
    "KHDC1L": "ENSG00000256980.4",
    "PRAMEF2": "ENSG00000120952.4",
    "TRIM43": "ENSG00000144015.4",
}


def require(condition, message):
    """Stop the analysis if an essential validation fails."""
    if not condition:
        raise ValueError(message)


def main():

    start = time.perf_counter()

    OUT.mkdir(parents=True, exist_ok=True)

    report = []

    def log(message=""):
        message = str(message)
        print(message)
        report.append(message)

    log("=" * 72)
    log("STEP 4: FSHD BIOMARKER SCORE RECONSTRUCTION")
    log("=" * 72)

    log(f"PyDESeq2 version: {pydeseq2.__version__}")
    log(f"CPU workers: {N_CPUS}")
    log(f"VST fit type: {FIT_TYPE}")
    log(f"Size factor method: {SIZE_FACTOR_METHOD}")

    # ---------------------------------------------------------
    # 1. Load and validate inputs
    # ---------------------------------------------------------

    log("\n1. INPUT VALIDATION")

    raw_path = config.RAW / config.COUNTS_FILE

    opener = gzip.open if raw_path.suffix == ".gz" else open

    with opener(raw_path, "rt", encoding="utf-8-sig",
                newline="") as handle:
        header = next(csv.reader(handle))

    sample_headers = header[1:]

    require(
        len(sample_headers) == len(set(sample_headers)),
        "Duplicate sample labels in original CSV header."
    )

    counts = pd.read_csv(raw_path, index_col=0)

    meta = pd.read_csv(
        config.PROCESSED / "metadata.csv",
        index_col=0
    )

    annotations = pd.read_csv(config.GENE_NAMES)

    require(counts.index.is_unique, "Duplicate gene IDs.")
    require(counts.columns.is_unique, "Duplicate sample IDs.")
    require(meta.index.is_unique, "Duplicate metadata IDs.")

    require(
        set(counts.columns) == set(meta.index),
        "Count and metadata sample IDs do not match."
    )

    counts = counts.loc[:, meta.index]

    values = counts.to_numpy(dtype=float)

    require(np.isfinite(values).all(), "Nonfinite counts.")
    require((values >= 0).all(), "Negative counts.")
    require(
        (values == np.floor(values)).all(),
        "Fractional counts."
    )

    require(
        counts.shape == (27506, 43),
        f"Unexpected raw matrix dimensions: {counts.shape}"
    )

    require(
        (counts.sum(axis=0) > 0).all(),
        "Empty sample library."
    )

    require(
        meta["condition"].isin(["Control", "FSHD"]).all(),
        "Unexpected or missing condition."
    )

    control_mask = meta["condition"].eq("Control")
    fshd_mask = meta["condition"].eq("FSHD")

    require(control_mask.sum() == 9, "Expected nine controls.")
    require(fshd_mask.sum() == 34, "Expected 34 FSHD samples.")

    all_zero = counts.eq(0).all(axis=1)
    n_all_zero = int(all_zero.sum())

    counts = counts.loc[~all_zero].astype("int64")

    n_positive = int(counts.gt(0).all(axis=1).sum())

    require(
        n_positive > 0,
        "No genes positive in every sample for ratio fitting."
    )

    log(f"Raw matrix: {values.shape}")
    log(f"All-zero genes removed: {n_all_zero}")
    log(f"Genes used for VST: {len(counts)}")
    log(f"Genes positive in all samples: {n_positive}")
    log(f"Controls: {int(control_mask.sum())}")
    log(f"FSHD samples: {int(fshd_mask.sum())}")
    log("Sample alignment: PASS")
    log("Raw count integrity: PASS")
    log("Original CSV header uniqueness: PASS")

    # ---------------------------------------------------------
    # 2. Validate biomarker identifiers
    # ---------------------------------------------------------

    log("\n2. BIOMARKER IDENTIFIERS")

    biomarkers = list(EXPECTED_BIOMARKERS)

    require(
        set(config.BIOMARKERS) == set(biomarkers),
        "Configured biomarkers differ from expected genes."
    )

    mapping = {}

    for symbol in biomarkers:

        rows = annotations.loc[
            annotations["gene_name"].eq(symbol),
            "gene_id"
        ]

        require(
            len(rows) == 1,
            f"Missing or ambiguous mapping: {symbol}"
        )

        gene_id = str(rows.iloc[0])

        require(
            gene_id == EXPECTED_BIOMARKERS[symbol],
            f"Unexpected identifier for {symbol}: {gene_id}"
        )

        require(
            gene_id in counts.index,
            f"Biomarker absent from counts: {symbol}"
        )

        mapping[symbol] = gene_id

        log(f"{symbol}: {gene_id} — PASS")

    mapping_table = pd.DataFrame({
        "gene_name": list(mapping),
        "gene_id": list(mapping.values())
    })

    mapping_table.to_csv(
        OUT / "biomarker_mapping.csv",
        index=False
    )

    # ---------------------------------------------------------
    # 3. Fit variance-stabilizing transformation
    # ---------------------------------------------------------

    log("\n3. NORMALIZATION AND VST")

    # PyDESeq2 expects samples x genes.
    x = counts.T.copy()

    dds = DeseqDataSet(
        counts=x,
        metadata=meta[["condition"]].copy(),
        design="~1",
        fit_type=FIT_TYPE,
        size_factors_fit_type=SIZE_FACTOR_METHOD,
        n_cpus=N_CPUS,
        quiet=False
    )

    dds.vst(
        use_design=False,
        fit_type=FIT_TYPE
    )

    require(
        "vst_counts" in dds.layers,
        "VST expression matrix not generated."
    )

    vst = pd.DataFrame(
        np.asarray(dds.layers["vst_counts"]),
        index=dds.obs_names,
        columns=dds.var_names
    )

    require(
        vst.shape == x.shape,
        "Unexpected transformed matrix dimensions."
    )

    require(
        vst.index.equals(x.index),
        "VST sample order mismatch."
    )

    require(
        vst.columns.equals(x.columns),
        "VST gene order mismatch."
    )

    require(
        np.isfinite(vst.to_numpy()).all(),
        "Nonfinite transformed expression."
    )

    require(
        "size_factors" in dds.obs.columns,
        "Size factors not found."
    )

    size_factors = dds.obs["size_factors"].astype(float)

    require(
        np.isfinite(size_factors).all(),
        "Nonfinite size factors."
    )

    require(
        (size_factors > 0).all(),
        "Nonpositive size factors."
    )

    size_factors.rename("size_factor").to_csv(
        OUT / "size_factors.csv",
        index_label="sample_id"
    )

    log(f"VST matrix shape: {vst.shape}")
    log(f"Minimum size factor: {size_factors.min():.6f}")
    log(f"Maximum size factor: {size_factors.max():.6f}")
    log(f"Median size factor: {size_factors.median():.6f}")
    log(f"Dataset fit_type attribute: {dds.fit_type}")
    log("VST finite-value validation: PASS")

    # ---------------------------------------------------------
    # 4. Extract biomarker expression
    # ---------------------------------------------------------

    log("\n4. BIOMARKER EXPRESSION")

    raw_biomarkers = x.loc[:, list(mapping.values())].copy()
    raw_biomarkers.columns = biomarkers

    normalized_biomarkers = raw_biomarkers.div(
        size_factors,
        axis=0
    )

    transformed = vst.loc[:, list(mapping.values())].copy()
    transformed.columns = biomarkers

    control_means = transformed.loc[control_mask].mean(axis=0)

    relative = transformed.subtract(control_means, axis=1)

    require(
        np.allclose(
            relative.loc[control_mask].mean(axis=0),
            0.0,
            atol=1e-10
        ),
        "Control centering validation failed."
    )

    raw_biomarkers.to_csv(
        OUT / "biomarker_raw_counts.csv",
        index_label="sample_id"
    )

    normalized_biomarkers.to_csv(
        OUT / "biomarker_normalized_counts.csv",
        index_label="sample_id"
    )

    transformed.to_csv(
        OUT / "biomarker_vst_expression.csv",
        index_label="sample_id"
    )

    relative.to_csv(
        OUT / "biomarker_relative_expression.csv",
        index_label="sample_id"
    )

    control_means.rename("control_mean_vst").to_csv(
        OUT / "biomarker_control_reference.csv",
        index_label="gene_name"
    )

    log("Gene-specific control reference means:")
    log(control_means.to_string())

    log("Control centering validation: PASS")

    # ---------------------------------------------------------
    # 5. Calculate composite scores
    # ---------------------------------------------------------

    log("\n5. COMPOSITE SCORE RECONSTRUCTION")

    centered_score = relative.sum(axis=1)

    minimum_score = float(centered_score.min())

    shifted_score = centered_score - minimum_score

    require(
        np.isclose(centered_score.loc[control_mask].mean(), 0.0),
        "Mean centered control score is not zero."
    )

    require(
        np.isclose(shifted_score.min(), 0.0),
        "Minimum shifted score is not zero."
    )

    require(
        np.allclose(
            shifted_score - centered_score,
            -minimum_score
        ),
        "Score shift is not constant."
    )

    require(
        np.isfinite(shifted_score).all(),
        "Nonfinite reconstructed scores."
    )

    # Apply the published-code threshold to relative VST
    # expression as an approximation, not an exact rlog criterion.
    above_threshold = relative.gt(EXPRESSION_THRESHOLD)

    table = pd.DataFrame(index=meta.index)

    table["condition"] = meta["condition"]

    table["score_control_centered"] = centered_score
    table["score_minimum_shifted"] = shifted_score

    table["deposited_score"] = pd.to_numeric(
        meta[config.SCORE_COL],
        errors="coerce"
    )

    table["deposited_group"] = pd.to_numeric(
        meta[config.GROUP_COL],
        errors="coerce"
    )

    table["n_biomarkers_above_2"] = above_threshold.sum(axis=1)

    table["any_biomarker_above_2"] = above_threshold.any(axis=1)

    for gene in biomarkers:
        table[f"{gene}_relative_vst"] = relative[gene]
        table[f"{gene}_above_2"] = above_threshold[gene]

    for variable in config.PATHOLOGY_VARS:
        if variable not in [config.SCORE_COL, config.GROUP_COL]:
            table[variable] = pd.to_numeric(
                meta[variable],
                errors="coerce"
            )

    require(
        len(table) == 43,
        "Unexpected number of reconstructed scores."
    )

    require(
        table.loc[fshd_mask, "deposited_group"].isin(
            [1, 2, 3, 4]
        ).all(),
        "Missing or invalid FSHD group."
    )

    table["display_group"] = "Control"

    table.loc[fshd_mask, "display_group"] = (
        "G" + table.loc[
            fshd_mask, "deposited_group"
        ].astype(int).astype(str)
    )

    table.to_csv(
        OUT / "biomarker_score.csv",
        index_label="sample_id"
    )

    log(f"Reconstructed scores: {len(table)}")
    log(f"Minimum centered score: {minimum_score:.6f}")
    log(f"Maximum centered score: {centered_score.max():.6f}")
    log(f"Minimum shifted score: {shifted_score.min():.6f}")
    log(f"Maximum shifted score: {shifted_score.max():.6f}")

    log(
        "Mean centered control score: "
        f"{centered_score.loc[control_mask].mean():.12f}"
    )

    log("Composite score validation: PASS")

    # ---------------------------------------------------------
    # 6. Descriptive summaries
    # ---------------------------------------------------------

    log("\n6. DESCRIPTIVE SCORE SUMMARIES")

    group_order = ["Control", "G1", "G2", "G3", "G4"]

    summary = table.groupby("display_group").agg(
        n_samples=("condition", "size"),
        centered_mean=("score_control_centered", "mean"),
        centered_median=("score_control_centered", "median"),
        shifted_min=("score_minimum_shifted", "min"),
        shifted_mean=("score_minimum_shifted", "mean"),
        shifted_median=("score_minimum_shifted", "median"),
        shifted_max=("score_minimum_shifted", "max"),
        deposited_n=("deposited_score", "count"),
        deposited_mean=("deposited_score", "mean"),
        samples_above_threshold=("any_biomarker_above_2", "sum")
    ).reindex(group_order)

    summary.to_csv(
        OUT / "score_by_group.csv",
        index_label="group"
    )

    log(summary.round(6).to_string())

    detection = above_threshold.groupby(
        meta["condition"]
    ).sum()

    detection.to_csv(
        OUT / "biomarker_threshold_detection.csv"
    )

    log("\nSamples above relative VST threshold 2:")
    log(detection.to_string())

    # ---------------------------------------------------------
    # 7. Figures
    # ---------------------------------------------------------

    log("\n7. GENERATING FIGURES")

    fig, ax = plt.subplots(figsize=(8, 5))

    group_values = [
        table.loc[
            table["display_group"].eq(group),
            "score_minimum_shifted"
        ].to_numpy()
        for group in group_order
    ]

    ax.boxplot(group_values, showfliers=False)

    rng = np.random.default_rng(42)

    for i, vals in enumerate(group_values, start=1):

        jitter = rng.uniform(-0.09, 0.09, len(vals))

        ax.scatter(
            i + jitter,
            vals,
            alpha=0.8,
            s=35
        )

    ax.set_xticks(range(1, 6))
    ax.set_xticklabels(group_order)

    ax.set_ylabel("Minimum-shifted biomarker score")
    ax.set_xlabel("Deposited expression group")
    ax.set_title("Reconstructed DUX4 biomarker scores")

    fig.tight_layout()

    fig.savefig(
        OUT / "score_by_group.png",
        dpi=200
    )

    plt.close(fig)

    # Heatmap of relative transformed biomarker expression.

    ordered = table.assign(
        group_order=table["display_group"].map({
            g: i for i, g in enumerate(group_order)
        })
    ).sort_values([
        "group_order",
        "score_minimum_shifted"
    ])

    heat = relative.loc[ordered.index].T

    fig, ax = plt.subplots(figsize=(13, 3.8))

    limit = max(float(np.abs(heat.to_numpy()).max()), 1.0)

    image = ax.imshow(
        heat.to_numpy(),
        aspect="auto",
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit
    )

    ax.set_yticks(range(len(biomarkers)))
    ax.set_yticklabels(biomarkers)

    ax.set_xticks(range(len(heat.columns)))
    ax.set_xticklabels(
        heat.columns,
        rotation=90,
        fontsize=6
    )

    boundary = 0

    for group in group_order[:-1]:
        boundary += int(
            table["display_group"].eq(group).sum()
        )
        ax.axvline(boundary - 0.5, color="black", linewidth=1)

    ax.set_title("Control-centered VST biomarker expression")

    fig.colorbar(
        image,
        ax=ax,
        label="Difference from control mean"
    )

    fig.tight_layout()

    fig.savefig(
        OUT / "biomarker_relative_expression_heatmap.png",
        dpi=200
    )

    plt.close(fig)

    log("Figures generated successfully.")

    # ---------------------------------------------------------
    # 8. Final validation report
    # ---------------------------------------------------------

    log("\n8. METHODOLOGICAL LIMITATIONS")

    log("VST is an approximation to the published rlog.")
    log("Parametric fitting replaces the original local fitting.")
    log("Normalization uses the broader raw gene matrix.")
    log("The threshold of 2 is applied on the relative VST scale.")
    log("Deposited groups are used, not independently reconstructed.")
    log("No clinical values have been imputed.")
    log("No optimization against the deposited score was performed.")
    log("No differential expression models have been refitted.")

    elapsed = (time.perf_counter() - start) / 60

    log("\n" + "=" * 72)
    log("ALL ESSENTIAL SCORE VALIDATION CHECKS PASSED")
    log(f"Runtime: {elapsed:.2f} minutes")
    log(f"Output directory: {OUT}")
    log("=" * 72)

    (OUT / "score_reconstruction_report.txt").write_text(
        "\n".join(report) + "\n",
        encoding="utf-8"
    )


if __name__ == "__main__":
    main()
