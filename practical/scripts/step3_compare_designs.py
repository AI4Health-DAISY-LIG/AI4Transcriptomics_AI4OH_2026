import pandas as pd

groups = ["FSHD", "G1", "G2", "G3", "G4"]

for group in groups:
    df1 = pd.read_csv(f"results/step3_de/de_{group}_vs_Control.csv", index_col=0)
    df2 = pd.read_csv(f"results/step3_de_with_batch/de_{group}_vs_Control.csv", index_col=0)

    genes1 = set(df1[df1["padj"] < 0.05].index)
    genes2 = set(df2[df2["padj"] < 0.05].index)

    print(group)
    print("Both:", len(genes1 & genes2))
    print("Only without batch:", len(genes1 - genes2))
    print("Only with batch:", len(genes2 - genes1))
    print()
    
# 10 gene les plus significatif 
import matplotlib.pyplot as plt

df = pd.read_csv("results/step3_de_with_batch/de_FSHD_vs_Control.csv")

top10 = df.sort_values("padj").head(10)
plt.figure(figsize=(8, 5))
plt.barh(top10["gene_name"], top10["log2FoldChange"])
plt.gca().invert_yaxis()
plt.xlabel("log2 Fold Change")
plt.title("Top 10 significant genes - FSHD vs Control")
plt.tight_layout()
plt.savefig("results/step3_de_with_batch/top10_genes.png")
plt.show()