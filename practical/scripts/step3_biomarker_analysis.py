
"""
Step 3.12: DUX4 biomarker and top DE gene analysis.

Extracts existing differential expression statistics
from batch-adjusted and unadjusted models.

No statistical models are refitted.
Original differential expression files are preserved.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DE_DIR = ROOT / "results" / "step3_de"
OUT = DE_DIR / "biomarker_analysis"

ALPHA = 0.05
EXPECTED_GENES = 19258

BIOMARKERS = {
    "LEUTX": "ENSG00000213921.6",
    "KHDC1L": "ENSG00000256980.4",
    "PRAMEF2": "ENSG00000120952.4",
    "TRIM43": "ENSG00000144015.4",
}

COMPARISONS = [
    "FSHD_vs_Control",
    "G1_vs_Control",
    "G2_vs_Control",
    "G3_vs_Control",
    "G4_vs_Control",
]

MODES = [
    "with_batch",
    "without_batch",
]

STAT_COLUMNS = [
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
]


def significance_status(padj):
    if pd.isna(padj):
        return "Unavailable"

    if padj < ALPHA:
        return "Significant"

    return "Not significant"


def expression_direction(lfc):
    if not np.isfinite(lfc):
        return "Unavailable"

    if lfc > 0:
        return "Upregulated"

    if lfc < 0:
        return "Downregulated"

    return "Zero"


def load_results(mode, comparison):
    path = DE_DIR / mode / f"de_{comparison}.csv"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df.index.name = "gene_id"

    required = set(STAT_COLUMNS + ["gene_name"])

    if not required.issubset(df.columns):
        missing = required.difference(df.columns)

        raise ValueError(
            f"Missing columns in {path}: {missing}"
        )

    if len(df) != EXPECTED_GENES:
        raise ValueError(
            f"Unexpected gene count in {path}"
        )

    if not df.index.is_unique:
        raise ValueError(
            f"Duplicate gene IDs in {path}"
        )

    for col in STAT_COLUMNS:
        df[col] = pd.to_numeric(
            df[col], errors="raise"
        )

    for col in ["pvalue", "padj"]:
        if not df[col].dropna().between(0, 1).all():
            raise ValueError(
                f"Invalid {col} values in {path}"
            )

    return df


def extract_biomarkers(df, mode, comparison):
    rows = []

    for gene, gene_id in BIOMARKERS.items():

        if gene_id not in df.index:
            raise ValueError(
                f"Biomarker missing: {gene}, "
                f"{gene_id}, {mode}, {comparison}"
            )

        result = df.loc[gene_id]

        if str(result["gene_name"]) != gene:
            raise ValueError(
                f"Gene annotation mismatch: {gene_id}"
            )

        row = {
            "model": mode,
            "comparison": comparison,
            "gene_name": gene,
            "gene_id": gene_id,
        }

        for col in STAT_COLUMNS:
            row[col] = result[col]

        row["significance"] = significance_status(
            result["padj"]
        )

        row["direction"] = expression_direction(
            result["log2FoldChange"]
        )

        rows.append(row)

    return rows


def extract_top10(df, mode, comparison):
    ranked = (
        df.reset_index()
        .dropna(subset=["padj"])
        .sort_values(
            ["padj", "pvalue", "gene_id"],
            ascending=True,
        )
        .head(10)
        .copy()
    )

    ranked.insert(0, "rank", range(1, len(ranked) + 1))
    ranked.insert(0, "comparison", comparison)
    ranked.insert(0, "model", mode)

    ranked["significance"] = ranked["padj"].apply(
        significance_status
    )

    ranked["direction"] = ranked[
        "log2FoldChange"
    ].apply(expression_direction)

    return ranked[
        [
            "model",
            "comparison",
            "rank",
            "gene_id",
            "gene_name",
        ]
        + STAT_COLUMNS
        + ["significance", "direction"]
    ]


def plot_biomarker_heatmap(primary):
    lfc = primary.pivot(
        index="gene_name",
        columns="comparison",
        values="log2FoldChange",
    ).reindex(
        index=list(BIOMARKERS),
        columns=COMPARISONS,
    )

    padj = primary.pivot(
        index="gene_name",
        columns="comparison",
        values="padj",
    ).reindex(
        index=list(BIOMARKERS),
        columns=COMPARISONS,
    )

    values = lfc.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]

    vmax = (
        max(1.0, np.max(np.abs(finite)))
        if finite.size
        else 1.0
    )

    fig, ax = plt.subplots(figsize=(10, 5))

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("lightgray")

    image = ax.imshow(
        np.ma.masked_invalid(values),
        cmap=cmap,
        vmin=-vmax,
        vmax=vmax,
        aspect="auto",
    )

    for i in range(len(BIOMARKERS)):
        for j in range(len(COMPARISONS)):
            value = values[i, j]
            q = padj.iloc[i, j]

            if not np.isfinite(value):
                label = "NA"
            else:
                label = f"{value:.2f}"

                if pd.isna(q):
                    label += " NA"
                elif q < ALPHA:
                    label += "*"

            color = (
                "white"
                if np.isfinite(value)
                and abs(value) > vmax * 0.6
                else "black"
            )

            ax.text(
                j, i, label,
                ha="center",
                va="center",
                color=color,
                fontsize=10,
            )

    ax.set_xticks(range(len(COMPARISONS)))
    ax.set_xticklabels(
        ["FSHD", "G1", "G2", "G3", "G4"]
    )

    ax.set_yticks(range(len(BIOMARKERS)))
    ax.set_yticklabels(list(BIOMARKERS))

    ax.set_xlabel("Comparison versus Control")

    ax.set_title(
        "DUX4 biomarkers: batch-adjusted log2 fold changes"
    )

    fig.colorbar(
        image, ax=ax, label="log2 fold change"
    )

    fig.text(
        0.5,
        0.02,
        "* adjusted p-value < 0.05; "
        "NA = unavailable estimate or adjusted p-value",
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(rect=[0, 0.06, 1, 1])

    fig.savefig(
        OUT / "biomarker_log2fc_heatmap.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def main():
    print("=" * 70)
    print("STEP 3.12: BIOMARKER AND TOP GENE ANALYSIS")
    print("=" * 70)

    biomarker_rows = []
    top10_tables = []

    for mode in MODES:
        for comparison in COMPARISONS:

            df = load_results(mode, comparison)

            biomarker_rows.extend(
                extract_biomarkers(
                    df, mode, comparison
                )
            )

            top10_tables.append(
                extract_top10(
                    df, mode, comparison
                )
            )

            print(
                f"{mode:15s} {comparison:20s} "
                "4 biomarkers found | PASS"
            )

    biomarkers = pd.DataFrame(biomarker_rows)

    top10 = pd.concat(
        top10_tables,
        ignore_index=True,
    )

    if len(biomarkers) != 40:
        raise ValueError(
            "Expected 40 biomarker records"
        )

    if len(top10) != 100:
        raise ValueError(
            "Expected 100 top-gene records"
        )

    if biomarkers.duplicated(
        ["model", "comparison", "gene_id"]
    ).any():
        raise ValueError(
            "Duplicate biomarker records"
        )

    primary = biomarkers.loc[
        biomarkers["model"].eq("with_batch")
    ].copy()

    unadjusted = biomarkers.loc[
        biomarkers["model"].eq("without_batch")
    ].copy()

    primary_top10 = top10.loc[
        top10["model"].eq("with_batch")
    ].copy()

    fshd_top10 = primary_top10.loc[
        primary_top10["comparison"].eq(
            "FSHD_vs_Control"
        )
    ].copy()

    comparison = primary.merge(
        unadjusted,
        on=["comparison", "gene_id", "gene_name"],
        suffixes=("_with", "_without"),
        validate="one_to_one",
    )

    comparison["delta_log2FoldChange"] = (
        comparison["log2FoldChange_with"]
        - comparison["log2FoldChange_without"]
    )

    comparison["significance_changed"] = (
        comparison["significance_with"]
        != comparison["significance_without"]
    )

    OUT.mkdir(parents=True, exist_ok=True)

    tables = {
        "biomarkers_all_models.csv": biomarkers,
        "biomarkers_primary.csv": primary,
        "biomarkers_unadjusted.csv": unadjusted,
        "biomarker_model_comparison.csv": comparison,
        "top10_all_models.csv": top10,
        "top10_primary_all_comparisons.csv": primary_top10,
        "top10_FSHD_vs_Control.csv": fshd_top10,
    }

    for filename, table in tables.items():
        table.to_csv(
            OUT / filename,
            index=False,
            float_format="%.15g",
        )

    plot_biomarker_heatmap(primary)

    summary = (
        primary.assign(
            significant=primary[
                "significance"
            ].eq("Significant")
        )
        .groupby("comparison")["significant"]
        .sum()
        .reindex(COMPARISONS)
    )

    report = "\n".join(
        [
            "STEP 3.12: BIOMARKER ANALYSIS REPORT",
            "=" * 70,
            "Primary models: batch-adjusted",
            "Sensitivity models: unadjusted",
            f"Significance threshold: {ALPHA}",
            "Matching: exact Ensembl gene identifiers",
            "Biomarker records: 40/40",
            "Top-gene records: 100/100",
            "",
            "PRIMARY BIOMARKER RESULTS",
            primary[
                [
                    "comparison",
                    "gene_name",
                    "baseMean",
                    "log2FoldChange",
                    "lfcSE",
                    "padj",
                    "significance",
                ]
            ].to_string(index=False),
            "",
            "SIGNIFICANT BIOMARKERS PER COMPARISON",
            summary.to_string(),
            "",
            "TOP 10 GENES: FSHD VS CONTROL",
            fshd_top10[
                [
                    "rank",
                    "gene_name",
                    "gene_id",
                    "log2FoldChange",
                    "padj",
                ]
            ].to_string(index=False),
            "",
            "Ranking: adjusted p-value, raw p-value, gene ID.",
            "No additional fold-change threshold.",
            "Original DE files preserved.",
            "No statistical models refitted.",
            "VALIDATION STATUS: PASS",
        ]
    )

    (OUT / "biomarker_analysis_report.txt").write_text(
        report + "\n",
        encoding="utf-8",
    )

    print()
    print(report)
    print()
    print(f"Results saved in: {OUT}")
    print("=" * 70)


if __name__ == "__main__":
    main()
