import pandas as pd
import numpy as np
import config  # noqa: E402


def read_file(
    path,
    comparaison: str = "G2_vs_Control",
    figure_or_table: str = "",
    comparison_label: str = "",
    padj_thresh: float = 0.05,
    lfc_thresh: float = 1.0,
) -> pd.DataFrame:
    """
    Reads a supplemental Excel table and keeps rows where:
      - biomarker == True
      - OR gene is significant (padj < padj_thresh and |log2FoldChange| >= lfc_thresh)
    Returns a DataFrame formatted to match paper_claims.csv.
    """
    df = pd.read_excel(path, skiprows=1, index_col=0)
    df = df[df.columns[:9]].copy()

    # Handle boolean or string "True"/"False" safely
    is_biomarker = df["biomarker"].astype(str).str.strip().str.lower() == "true"
    is_significant = (df["padj"] < padj_thresh) & (
        df["log2FoldChange"].abs() >= lfc_thresh
    )

    filtered = df[is_biomarker | is_significant].copy()
    if filtered.empty:
        return pd.DataFrame()

    # Default figure/table name from the Excel filename if not passed
    if not figure_or_table:
        figure_or_table = path.stem  # e.g., "Supplemental Table S5"

    # Build readable comparison label if not passed (e.g., "G1_vs_Control" -> "group 1 FSHD vs controls")
    if not comparison_label:
        group_num = comparaison.split("_")[0].replace("G", "")
        comparison_label = f"group {group_num} FSHD vs controls"

    reasons = np.where(
        is_biomarker[filtered.index] & is_significant[filtered.index],
        "Biomarker & Significant",
        np.where(is_biomarker[filtered.index], "Biomarker", "Significant DE"),
    )

    notes = [
        f"{reason}; log2FC={lfc:.4f}; padj={padj:.2e}; ensembl={ens}"
        for reason, lfc, padj, ens in zip(
            reasons, filtered["log2FoldChange"], filtered["padj"], filtered.index
        )
    ]

    return pd.DataFrame(
        {
            "claim_id": "",
            "figure_or_table": figure_or_table,
            "comparison": comparison_label,
            "my_contrast": comparaison,
            "gene": filtered["gene_name"].astype(str),
            "direction_in_paper": np.where(
                filtered["log2FoldChange"] > 0, "up", "down"
            ),
            "value_in_paper": filtered["log2FoldChange"].round(4).astype(str),
            "notes": notes,
        }
    )


if __name__ == "__main__":
    claims_path = config.ROOT / "paper" / "paper_claims.csv"
    claims = pd.read_csv(claims_path, dtype=str)

    tables = [
        (
            config.RAW / "ddy364_supp" / "Supplemental Table S5.xlsx",
            "G1_vs_Control",
            "Table S5",
        ),
        (
            config.RAW / "ddy364_supp" / "Supplemental Table S6.xlsx",
            "G2_vs_Control",
            "Table S6",
        ),
        (
            config.RAW / "ddy364_supp" / "Supplemental Table S8.xlsx",
            "G3_vs_Control",
            "Table S8",
        ),
        (
            config.RAW / "ddy364_supp" / "Supplemental Table S10.xlsx",
            "G4_vs_Control",
            "Table S10",
        ),
    ]

    extracted_dfs = [
        read_file(path, comparaison=contrast, figure_or_table=table_name)
        for path, contrast, table_name in tables
    ]
    extracted_dfs = [d for d in extracted_dfs if not d.empty]

    if extracted_dfs:
        new_claims = pd.concat(extracted_dfs, ignore_index=True)

        # Continue numbering from the highest existing C-number (e.g., C1 -> C2)
        existing_nums = (
            claims["claim_id"]
            .dropna()
            .str.extract(r"C(\d+)", expand=False)
            .dropna()
            .astype(int)
        )
        start_id = (existing_nums.max() + 1) if not existing_nums.empty else 1
        new_claims["claim_id"] = [
            f"C{i}" for i in range(start_id, start_id + len(new_claims))
        ]

        # Append and save
        claims = pd.concat([claims, new_claims], ignore_index=True)
        claims.to_csv(claims_path, index=False)
        print(
            f"Appended {len(new_claims)} rows. Total claims in {claims_path}: {len(claims)}"
        )
    else:
        print("No biomarkers or significant genes matched the thresholds.")
