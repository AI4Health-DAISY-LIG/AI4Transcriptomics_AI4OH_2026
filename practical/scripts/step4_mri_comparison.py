"""Step 4: compare DUX4 scores between the MRI groups in Figure 2.

Inputs:
  results/step4_comparison/biomarker_score.csv   DUX4 score for each biopsy
  data/processed/metadata.csv                   STIR and T1 ratings from GEO

The script matches FSHD biopsies by sample ID.
  Normal MRI   STIR = 0 and T1 = 0
  STIR+ MRI    STIR > 0, regardless of T1

Biopsies with STIR = 0 and T1 > 0 fall outside both groups.
The output lists these biopsies and shows their MRI ratings.

Output (results/step4_comparison/):
  mri_comparison.txt   sample count, mean and SD for each group,
                       two-sided Welch t-test p-value and excluded sample IDs

Run from practical: uv run python scripts/step4_mri_comparison.py
"""

from pathlib import Path

import pandas as pd
from scipy.stats import ttest_ind


def main():
    practical = Path(__file__).resolve().parents[1]
    results = practical / "results" / "step4_comparison"

    scores = pd.read_csv(results / "biomarker_score.csv", index_col=0)
    metadata = pd.read_csv(practical / "data/processed/metadata.csv",index_col=0,)

    # Keep FSHD biopsies and match the MRI ratings by sample ID
    scores = scores.loc[scores["condition"] == "FSHD", ["my_score"]]
    data = scores.join(metadata[["char:stir", "char:t1"]],how="left",validate="one_to_one",)

    missing = data.isna().any(axis=1)
    if missing.any():
        ids = ", ".join(data.index[missing].astype(str))
        raise ValueError(f"Missing DUX4 score or MRI rating for: {ids}")

    # Normal MRI requires STIR = 0 and T1 = 0.
    # STIR+ MRI requires STIR > 0, regardless of T1.
    normal_mri = (data["char:stir"] == 0) & (data["char:t1"] == 0)
    stir_positive = data["char:stir"] > 0

    normal_scores = data.loc[normal_mri, "my_score"]
    positive_scores = data.loc[stir_positive, "my_score"]

    if min(len(normal_scores), len(positive_scores)) < 2:
        raise ValueError("Both MRI groups need at least two biopsies.")

    # Welch's t-test allows the two groups to have different variances.
    test = ttest_ind(positive_scores, normal_scores, equal_var=False)
    lines = ["Figure 2: comparison of mean DUX4 scores"]

    for label, group in [
        ("Normal MRI", normal_scores),
        ("STIR+ MRI", positive_scores),]:
        lines.append(
            f"{label}: n={len(group)}, "
            f"mean={group.mean():.2f}, SD={group.std():.2f}" )

    lines.append(f"Welch t-test (two-sided): p={test.pvalue:.6g}")

    # A biopsy with abnormal T1 and STIR = 0 fits neither group.
    outside_groups = data.loc[~(normal_mri | stir_positive)]
    if not outside_groups.empty:
        lines.append("Biopsies outside the two Figure 2 groups:")
        for sample_id, row in outside_groups.iterrows():
            lines.append(
                f"{sample_id}: STIR={row['char:stir']:g}, "
                f"T1={row['char:t1']:g}. T1 is abnormal and STIR is zero.")

    summary = "\n".join(lines)
    output_file = results / "mri_comparison.txt"
    output_file.write_text(summary + "\n", encoding="utf-8")
    print(summary)
    print(f"Saved to {output_file}")


if __name__ == "__main__":
    main()