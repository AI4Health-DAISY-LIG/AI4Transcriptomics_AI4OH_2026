"""Step 2: check whether the four DUX4 biomarkers pass the gene filter.

Inputs:
  data/raw/GSE115650_biopsy_genecounts.csv.gz
  data/processed/gene_names.csv

Output:
  results/step2_qc/biomarker_check.txt

Run from the repository root:
  python practical/results/step2_qc/step2_biomarker_check.py
"""

from pathlib import Path

import pandas as pd

PRACTICAL = Path(__file__).resolve().parents[1]
RESULTS = PRACTICAL / "results" / "step2_qc"
MIN_COUNT = 10
MIN_SAMPLES = 9
BIOMARKERS = ["LEUTX", "TRIM43", "PRAMEF2", "KHDC1L"]



def main():
    # 1. Read the raw counts and the gene annotation table.
    counts = pd.read_csv(
        PRACTICAL / "data/raw/GSE115650_biopsy_genecounts.csv.gz",
        index_col=0,
    )
    names = pd.read_csv(PRACTICAL / "data/processed/gene_names.csv")

    lines = [f"Filter: at least {MIN_COUNT} raw counts in at least {MIN_SAMPLES} samples"]

    # 2. Match each biomarker to its Ensembl ID and count qualifying samples.
    for gene in BIOMARKERS:
        gene_ids = names.loc[names["gene_name"] == gene, "gene_id"]
        matched_ids = counts.index.intersection(gene_ids)

        if len(matched_ids) != 1:
            lines.append(f"{gene}: found {len(matched_ids)} matching gene IDs")
            continue

        gene_counts = counts.loc[matched_ids[0]]
        n_samples = (gene_counts >= MIN_COUNT).sum()
        status = "passes" if n_samples >= MIN_SAMPLES else "fails"
        lines.append(
            f"{gene}: {n_samples}/{counts.shape[1]} samples with "
            f">= {MIN_COUNT} raw counts ({status})")

    # 3. Save the results for the worksheet.
    report = "\n".join(lines)
    (RESULTS / "biomarker_check.txt").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()