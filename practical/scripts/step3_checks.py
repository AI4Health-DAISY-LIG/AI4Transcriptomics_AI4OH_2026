"""Step 3 checks: two robustness checks behind the numbers in worksheets/step3_de.md.

1. Design: refit every contrast WITHOUT batch and compare its significant genes with the
   main results in results/step3_de/ (fitted WITH batch by step3_differential_expression.py).
2. Outliers: fit group 1 and the controls alone (~ group), with and without the two
   PCA outliers 01-0037 and 32-0016 (step 2), and count the significant genes.

Inputs:  data/processed/counts_filtered.csv, metadata.csv, results/step3_de/de_*.csv
Outputs (results/step3_de/):
  design_comparison.csv   per contrast: genes significant with batch, without, in both, in one only
  outlier_check.txt       group 1 vs Control with and without the two outliers

Run after step 3:  uv run python scripts/step3_checks.py
"""

from __future__ import annotations

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import config

OUT = config.RESULTS / "step3_de"
ALPHA = 0.05
OUTLIERS = ["01-0037", "32-0016"]


def significant(x: pd.DataFrame, meta: pd.DataFrame, factor: str, design: str) -> dict[str, set[str]]:
    """Fit one model and return, for each level against Control, the genes with padj < ALPHA."""
    dds = DeseqDataSet(counts=x, metadata=meta, design=design, quiet=True)
    dds.deseq2()
    out = {}
    for level in sorted(set(meta[factor]) - {config.REFERENCE_LEVEL}):
        stats = DeseqStats(dds, contrast=[factor, level, config.REFERENCE_LEVEL], alpha=ALPHA, quiet=True)
        stats.summary()
        res = stats.results_df
        out[f"{level}_vs_{config.REFERENCE_LEVEL}"] = set(res.index[res["padj"] < ALPHA])
    return out


def main() -> None:
    counts = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0).loc[counts.columns]
    x = counts.T.round().astype(int)

    # Same groups as step 3: the authors' rnaseq.rank, controls as the reference.
    rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    meta["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())
    meta.loc[meta["condition"] == config.REFERENCE_LEVEL, "group"] = config.REFERENCE_LEVEL

    # 1. Design comparison: no-batch fits here, with-batch results from step 3.
    no_batch = significant(x, meta[["condition"]], "condition", "~ condition")
    no_batch |= significant(x, meta[["group"]], "group", "~ group")
    rows = []
    for tag, without in no_batch.items():
        res = pd.read_csv(OUT / f"de_{tag}.csv", index_col=0)
        with_batch = set(res.index[res["padj"] < ALPHA])
        rows.append({"contrast": tag, "with_batch": len(with_batch), "without_batch": len(without),
                     "in_both": len(with_batch & without), "without_batch_only": len(without - with_batch),
                     "with_batch_only": len(with_batch - without)})
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "design_comparison.csv", index=False)
    print(table.to_string(index=False))

    # 2. Outlier check: group 1 and controls only, ~ group, with and without the outliers.
    lines = ["group 1 vs Control, fitted on group 1 and the controls only, design ~ group (no batch)"]
    for label, drop in [("with the outliers", []), ("without 01-0037 and 32-0016", OUTLIERS)]:
        keep = meta.index[meta["group"].isin(["G1", config.REFERENCE_LEVEL]) & ~meta.index.isin(drop)]
        n_g1 = int((meta.loc[keep, "group"] == "G1").sum())
        sig = significant(x.loc[keep], meta.loc[keep, ["group"]], "group", "~ group")["G1_vs_Control"]
        lines.append(f"{label}: G1 n={n_g1}, Control n=9, genes padj < {ALPHA}: {len(sig)}")
    (OUT / "outlier_check.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
