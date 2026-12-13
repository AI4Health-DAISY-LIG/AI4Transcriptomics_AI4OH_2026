import pandas as pd

g3 = pd.read_excel("doc/Supplemental Table S8.xlsx",
                   sheet_name="All biomarkers statistics",
                   index_col=0)

g4 = pd.read_excel("doc/Supplemental Table S10.xlsx",
                   sheet_name="All biomarkers statistics",
                   index_col=0)

g1 = pd.read_excel("doc/Supplemental Table S5.xlsx",
                   header=1,
                   index_col=0)
                   
# First five genes listed in supplementary table S5
genes = ["PRG4", "COMP", "MARCO", "TNMD", "TNC"]

g1 = g1[g1["gene_name"].isin(genes)]

def prepare_table(table, group, source):

    claims = pd.DataFrame()

    claims["gene"] = table.index
    claims["claim_id"] = source + "_" + table["gene_name"].values
    claims["figure_or_table"] = source
    claims["comparison"] = group + " vs Control"
    claims["my_contrast"] = group + "_vs_Control"
    claims["direction_in_paper"] = [
        "up" if fc > 0 else "down" if fc < 0 else "unchanged"
        for fc in table["log2FoldChange"]
    ]
    claims["value_in_paper"] = table["log2FoldChange"].values
    claims["notes"] = table["gene_name"].values

    return claims


claims_g1 = prepare_table(g1, "G1", "S5")
claims_g3 = prepare_table(g3, "G3", "S8")
claims_g4 = prepare_table(g4, "G4", "S10")

claims = pd.concat([claims_g1, claims_g3, claims_g4])

claims.to_csv("paper/paper_claims.csv", index=False)

print(claims)
print("Number of rows:", len(claims))