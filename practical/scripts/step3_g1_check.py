"""Step 3: count differentially expressed genes in G1 vs Control.

Input:
  results/step3_de/de_G1_vs_Control.csv   batch-adjusted results from Step 3

Output:
  results/step3_de/g1_check.txt          significant, upregulated and downregulated counts

Run from practical/:
  uv run python scripts/step3_g1_check.py
"""

import pandas as pd

import config

RESULTS = config.RESULTS / "step3_de"
ALPHA = 0.05


def main():
    # 1. Read the batch-adjusted G1 vs Control results.
    results = pd.read_csv(RESULTS / "de_G1_vs_Control.csv", index_col=0)

    # 2. Keep genes with an adjusted p-value below 0.05.
    significant = results.loc[results["padj"] < ALPHA]
    fold_change = significant["log2FoldChange"]

    # Positive fold change means higher expression in G1 than in controls.
    higher = (fold_change > 0).sum()
    lower = (fold_change < 0).sum()

    # 3. Save the counts for the worksheet.
    summary = (
        "G1 vs Control (with batch)\n"
        f"Significant genes (padj < {ALPHA}): {len(significant)}\n"
        f"Higher expression in G1: {higher}\n"
        f"Lower expression in G1: {lower}\n"
    )

    output = RESULTS / "g1_check.txt"
    output.write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()