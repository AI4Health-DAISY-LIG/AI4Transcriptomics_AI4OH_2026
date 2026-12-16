from pathlib import Path
import pandas as pd

without_batch = Path("results/step3_de_no_batch")
with_batch = Path("results/step3_de")
rows = []

for file in sorted(without_batch.glob("de_*.csv")):
    before = pd.read_csv(file, index_col=0)
    after = pd.read_csv(with_batch / file.name, index_col=0)

    genes_before = set(before.index[before["padj"] < 0.05])
    genes_after = set(after.index[after["padj"] < 0.05])

    rows.append({
        "comparison": file.stem.removeprefix("de_"),
        "both": len(genes_before & genes_after),
        "only_without_batch": len(genes_before - genes_after),
        "only_with_batch": len(genes_after - genes_before),
    })

comparison = pd.DataFrame(rows)
comparison.to_csv(with_batch / "design_comparison.csv", index=False)
print(comparison.to_string(index=False))
