
import pandas as pd

meta = pd.read_csv("data/processed/metadata.csv", index_col=0)
scores = pd.read_csv("results/step4_comparison/biomarker_score.csv", index_col=0)

data = scores.join(meta[["char:stir", "char:t1"]])

fshd = data[data["condition"] == "FSHD"]

stir_positive = fshd[fshd["char:stir"] > 0]
mri_normal = fshd[(fshd["char:stir"] == 0) & (fshd["char:t1"] == 0)]

dux4_positive = stir_positive[stir_positive["deposited_group"] >= 2]

print("STIR positive:", len(stir_positive))
print("STIR positive with DUX4 expression:", len(dux4_positive))

print("Mean score MRI normal:", mri_normal["my_score"].mean())
print("Mean score STIR positive:", stir_positive["my_score"].mean())

counts = pd.read_csv("data/processed/counts_filtered.csv", index_col=0)
names = pd.read_csv("data/processed/gene_names.csv")

genes = ["LEUTX", "KHDC1L", "PRAMEF2", "TRIM43"]
ids = names[names["gene_name"].isin(genes)]["gene_id"]
controls = meta[meta["condition"] == "Control"].index

print(counts.loc[ids, controls])


print(fshd["deposited_score"].corr(fshd["char:stir"], method="spearman"))
print(fshd["deposited_score"].corr(meta["char:path.score"], method="spearman"))