"""Step 3: compare differential expression with and without batch.

Inputs:
  data/processed/counts_filtered.csv   filtered raw counts from Step 2
  data/processed/metadata.csv          sample metadata from Step 2
  results/step3_de/de_*.csv            results from the batch-adjusted Step 3 run

Output:
  results/step3_de/design_comparison.csv
      Number of significant genes shared by both models or found in only one.

Run from practical/:
  uv run python scripts/step3_comparison.py
"""

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import config

RESULTS = config.RESULTS / "step3_de"
ALPHA = 0.05


def main():
    # 1. Read the counts and put the samples in the same order in both tables.
    raw_counts = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
    metadata = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    metadata = metadata.loc[raw_counts.columns].copy()

    # PyDESeq2 expects samples in rows and genes in columns.
    counts = raw_counts.T.round().astype(int)

    # 2. Convert the authors' ranks into G1, G2, G3 and G4.
    rank = pd.to_numeric(metadata[config.GROUP_COL], errors="coerce")
    metadata["group"] = ("G" + rank.astype("Int64").astype(str)).where(rank.notna())

    control = config.REFERENCE_LEVEL
    metadata.loc[metadata["condition"] == control, "group"] = control

    comparisons = {
        "condition": ["FSHD"],
        "group": ["G1", "G2", "G3", "G4"],
    }
    rows = []

    # 3. Fit one model per variable without batch.
    for variable, groups in comparisons.items():
        model_metadata = metadata[[variable]].dropna().copy()
        model_metadata[variable] = model_metadata[variable].astype("category")
        model_counts = counts.loc[model_metadata.index]

        print(f"Fitting ~ {variable} without batch...", flush=True)
        dataset = DeseqDataSet(
            counts=model_counts,
            metadata=model_metadata,
            design=f"~ {variable}",
            quiet=True,)
        dataset.deseq2()

        # 4. Compare the significant Ensembl IDs for each contrast.
        for group in groups:
            name = f"{group}_vs_{control}"
            test = DeseqStats(
                dataset,
                contrast=[variable, group, control],
                alpha=ALPHA,
                quiet=True, )
            test.summary()

            without_batch = test.results_df
            with_batch = pd.read_csv(RESULTS / f"de_{name}.csv", index_col=0)

            if set(with_batch.index) != set(without_batch.index):
                raise ValueError(f"{name}: the two results contain different gene IDs.")

            genes_with = set(with_batch.index[with_batch["padj"] < ALPHA])
            genes_without = set(without_batch.index[without_batch["padj"] < ALPHA])

            rows.append({
                "Contrast": f"{group} vs {control}",
                "With batch": len(genes_with),
                "Without batch": len(genes_without),
                "Both models": len(genes_with & genes_without),
                "With batch only": len(genes_with - genes_without),
                "Without batch only": len(genes_without - genes_with),})

    # 5. Save the table for the worksheet.
    comparison = pd.DataFrame(rows)
    output = RESULTS / "design_comparison.csv"
    comparison.to_csv(output, index=False)
    print(comparison.to_string(index=False))
    print(f"\nSaved to {output}")


if __name__ == "__main__":
    main()