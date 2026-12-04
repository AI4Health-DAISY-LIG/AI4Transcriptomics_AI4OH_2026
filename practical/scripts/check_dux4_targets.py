from pathlib import Path
import pandas as pd

# Targets from the authors' data/mk.rda:
# https://github.com/chaochaowong/FSHD-Biopsy-RNA-seq
# TRIM43CP is excluded, as in their scripts/rankScore.R.
targets = """
ENSG00000116721 ENSG00000116726 ENSG00000120952 ENSG00000124900 ENSG00000128253 ENSG00000133101
ENSG00000144010 ENSG00000144015 ENSG00000157765 ENSG00000163286 ENSG00000166013 ENSG00000168930
ENSG00000169548 ENSG00000171872 ENSG00000178928 ENSG00000179172 ENSG00000180532 ENSG00000182053
ENSG00000182315 ENSG00000182330 ENSG00000187545 ENSG00000204449 ENSG00000204455 ENSG00000204479
ENSG00000204480 ENSG00000204481 ENSG00000204501 ENSG00000204505 ENSG00000204510 ENSG00000205718
ENSG00000213921 ENSG00000215372 ENSG00000225581 ENSG00000230522 ENSG00000232423 ENSG00000235268
ENSG00000236217 ENSG00000237247 ENSG00000237706 ENSG00000239810 ENSG00000243073 ENSG00000249156
ENSG00000249910 ENSG00000250386 ENSG00000251258 ENSG00000251360 ENSG00000254764 ENSG00000256980
ENSG00000257951 ENSG00000258873 ENSG00000269466 ENSG00000270601 ENSG00000279169 ENSG00000279804
""".split()

folder = Path("results/step3_de")
rows = []

for group in ["G3", "G4"]:
    results = pd.read_csv(folder / f"de_{group}_vs_Control.csv", index_col=0)
    gene_ids = results.index.str.split(".").str[0]
    selected = results.loc[gene_ids.isin(targets)]

    significant = selected["padj"] < 0.05
    large_change = selected["log2FoldChange"].abs() > 2

    rows.append({
        "group": group,
        "targets_total": len(targets),
        "targets_found": len(selected),
        "padj_below_0.05": int(significant.sum()),
        "padj_below_0.05_and_abs_log2FC_above_2":
            int((significant & large_change).sum()),
    })

table = pd.DataFrame(rows)
table.to_csv("results/step4_comparison/dux4_target_counts.csv", index=False)
print(table.to_string(index=False))
