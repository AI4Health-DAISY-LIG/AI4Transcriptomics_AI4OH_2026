
"""
Step 3.10: Generate final differential expression summaries.

Primary analysis: batch-adjusted models.
Sensitivity analysis: unadjusted models.

This script reads existing differential expression results.
It does not refit PyDESeq2 models or modify original results.
"""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DE_DIR = ROOT / "results" / "step3_de"
OUT = DE_DIR / "final_summary"

ALPHA = 0.05
EXPECTED_GENES = 19258

COMPARISONS = {
    "FSHD_vs_Control": 34,
    "G1_vs_Control": 10,
    "G2_vs_Control": 5,
    "G3_vs_Control": 13,
    "G4_vs_Control": 6,
}

EXPECTED_PRIMARY = {
    "FSHD_vs_Control": (19220, 3543, 2829, 714),
    "G1_vs_Control": (19180, 786, 736, 50),
    "G2_vs_Control": (19180, 209, 194, 15),
    "G3_vs_Control": (19180, 1888, 1509, 379),
    "G4_vs_Control": (19180, 6106, 3657, 2449),
}

EXPECTED_UNADJUSTED = {
    "FSHD_vs_Control": 6557,
    "G1_vs_Control": 3150,
    "G2_vs_Control": 366,
    "G3_vs_Control": 3808,
    "G4_vs_Control": 9615,
}


def summarize_comparison(mode, comparison, n_fshd):
    path = DE_DIR / mode / f"de_{comparison}.csv"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, index_col=0)

    required = {"pvalue", "padj", "log2FoldChange"}

    if not required.issubset(df.columns):
        raise ValueError(f"Missing required columns: {path}")

    if len(df) != EXPECTED_GENES:
        raise ValueError(f"Unexpected gene count: {path}")

    if not df.index.is_unique:
        raise ValueError(f"Duplicate gene identifiers: {path}")

    pvalue = pd.to_numeric(df["pvalue"], errors="raise")
    padj = pd.to_numeric(df["padj"], errors="raise")
    lfc = pd.to_numeric(df["log2FoldChange"], errors="raise")

    for name, values in [("pvalue", pvalue), ("padj", padj)]:
        valid = values.dropna()

        if not valid.between(0, 1).all():
            raise ValueError(f"Invalid {name}: {path}")

    if (padj.notna() & pvalue.isna()).any():
        raise ValueError(f"Adjusted p-value without raw p-value: {path}")

    significant = padj.lt(ALPHA)

    if not np.isfinite(lfc[significant]).all():
        raise ValueError(f"Invalid significant fold changes: {path}")

    n_input = len(df)
    n_pvalue = int(pvalue.notna().sum())
    n_padj = int(padj.notna().sum())
    n_sig = int(significant.sum())

    n_up = int((significant & lfc.gt(0)).sum())
    n_down = int((significant & lfc.lt(0)).sum())
    n_zero = int((significant & lfc.eq(0)).sum())

    if n_sig != n_up + n_down + n_zero:
        raise ValueError(f"Direction counts inconsistent: {path}")

    if n_zero != 0:
        raise ValueError(f"Significant zero fold changes: {path}")

    if mode == "with_batch":
        observed = (n_padj, n_sig, n_up, n_down)

        if observed != EXPECTED_PRIMARY[comparison]:
            raise ValueError(
                f"Primary results differ from verified counts: {comparison}"
            )

    else:
        if n_sig != EXPECTED_UNADJUSTED[comparison]:
            raise ValueError(
                f"Unadjusted results differ from verified counts: {comparison}"
            )

    factor = (
        "condition"
        if comparison == "FSHD_vs_Control"
        else "group"
    )

    design = (
        f"~ batch + {factor}"
        if mode == "with_batch"
        else f"~ {factor}"
    )

    return {
        "comparison": comparison,
        "model": mode,
        "design": design,
        "fshd_samples_in_contrast": n_fshd,
        "control_samples_in_contrast": 9,
        "total_samples_in_fitted_model": 43,
        "input_genes": n_input,
        "valid_pvalue": n_pvalue,
        "valid_padj": n_padj,
        "missing_padj": n_input - n_padj,
        "significant": n_sig,
        "upregulated": n_up,
        "downregulated": n_down,
        "significant_percent": (
            100 * n_sig / n_padj if n_padj else np.nan
        ),
        "upregulated_percent": (
            100 * n_up / n_sig if n_sig else np.nan
        ),
        "downregulated_percent": (
            100 * n_down / n_sig if n_sig else np.nan
        ),
        "alpha": ALPHA,
        "validation": "PASS",
    }


def main():
    print("=" * 70)
    print("STEP 3.10: FINAL DIFFERENTIAL EXPRESSION SUMMARY")
    print("=" * 70)

    rows = []

    for mode in ["with_batch", "without_batch"]:
        for comparison, n_fshd in COMPARISONS.items():
            row = summarize_comparison(
                mode, comparison, n_fshd
            )
            rows.append(row)

            print(
                f"{mode:15s} {comparison:20s} "
                f"significant={row['significant']:5d} "
                f"PASS"
            )

    combined = pd.DataFrame(rows)

    primary = combined.loc[
        combined["model"].eq("with_batch")
    ].copy()

    sensitivity = combined.loc[
        combined["model"].eq("without_batch")
    ].copy()

    worksheet = primary[
        [
            "comparison",
            "valid_padj",
            "significant",
            "upregulated",
            "downregulated",
        ]
    ].copy()

    worksheet = worksheet.rename(
        columns={
            "valid_padj": "genes_tested"
        }
    )

    OUT.mkdir(parents=True, exist_ok=True)

    primary.to_csv(
        OUT / "primary_de_summary.csv",
        index=False,
        float_format="%.6f",
    )

    sensitivity.to_csv(
        OUT / "unadjusted_de_summary.csv",
        index=False,
        float_format="%.6f",
    )

    combined.to_csv(
        OUT / "combined_de_summary.csv",
        index=False,
        float_format="%.6f",
    )

    worksheet.to_csv(
        OUT / "worksheet_de_table.csv",
        index=False,
    )

    report = "\n".join(
        [
            "STEP 3.10: FINAL DE SUMMARY",
            "=" * 70,
            "Primary models: batch-adjusted",
            "Sensitivity models: unadjusted",
            "Reference category: Control",
            f"Adjusted p-value threshold: {ALPHA}",
            f"Input genes per comparison: {EXPECTED_GENES}",
            "Genes tested: available adjusted p-values",
            "Raw p-value availability is reported separately.",
            "No additional fold-change threshold.",
            "All 43 samples included in each fitted model.",
            "",
            "PRIMARY RESULTS",
            worksheet.to_string(index=False),
            "",
            "ADDITIONAL METRICS",
            primary[
                [
                    "comparison",
                    "missing_padj",
                    "significant_percent",
                    "upregulated_percent",
                    "downregulated_percent",
                ]
            ].to_string(index=False),
            "",
            "VALIDATION: 10/10 comparisons passed.",
            "Original DE files preserved.",
            "No statistical models refitted.",
        ]
    )

    (OUT / "final_de_summary_report.txt").write_text(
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
