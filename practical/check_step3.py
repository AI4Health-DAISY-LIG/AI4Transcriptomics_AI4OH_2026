
import pandas as pd

groups = ["FSHD", "G1", "G2", "G3", "G4"]

for group in groups:
    file = "de_" + group + "_vs_Control.csv"

    a = pd.read_csv("results/step3_de_no_batch/" + file, index_col=0)
    b = pd.read_csv("results/step3_de_with_batch/" + file, index_col=0)

    genes_a = set(a.index[a["padj"] < 0.05])
    genes_b = set(b.index[b["padj"] < 0.05])

    print(group)
    print("Both:", len(genes_a & genes_b))
    print("Only without batch:", len(genes_a - genes_b))
    print("Only with batch:", len(genes_b - genes_a))
