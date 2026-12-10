"""Step 4: compare your analysis with what the paper reports.

Part A, the biomarker score. The paper scores each biopsy from four DUX4 target genes
and deposits that score and the resulting group on GEO. You write `biomarker_score`
from the paper's Methods; the script then compares your score with the deposited one
and with the MRI and pathology variables.

Part B, the claims. You fill paper/paper_claims.csv; the script joins each claimed gene
with your differential expression results.

Inputs:
  data/raw/<counts>, data/processed/metadata.csv, data/processed/gene_names.csv
  results/step3_de/de_*.csv, paper/paper_claims.csv
Outputs (results/step4_comparison/):
  biomarker_score.csv                 your score next to the authors' score and group
  score_mine_vs_deposited.png
  score_correlations.csv              Spearman of your score with the deposited variables
  claims_vs_results_<contrast>.csv    each claimed gene with your padj, log2FC, direction check
  progressive_expression_C4_C5.csv
  summary.txt

Run:  uv run python scripts/step4_compare_with_paper.py
"""

from __future__ import annotations

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05



def biomarker_score(counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame) -> pd.Series:
    """Calculate the FSHD score using the four DUX4 target genes."""

    from pydeseq2.dds import DeseqDataSet

    # genes at least one read
    expressed = counts.loc[counts.sum(axis=1) > 0]
    x = expressed.T.round().astype(int)

    # Apply VST instead of the rlog transformation used in the paper
    dds = DeseqDataSet(
        counts=x,
        metadata=meta[["condition"]],
        design="~ condition",
        quiet=True
    )
    dds.vst(use_design=False)

    vst = pd.DataFrame(
        dds.layers["vst_counts"],
        index=x.index,
        columns=x.columns
    )

    #IDs of the four biomarker genes
    name_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id"]))
    ids = [name_to_id[gene] for gene in config.BIOMARKERS]

    # expression values of genes
    biomarker_values = vst[ids]

    # Calculate average expression in control samples
    controls = meta.index[meta["condition"] == config.REFERENCE_LEVEL]
    control_average = biomarker_values.loc[controls].mean(axis=0)

    # Calculate score by adding differences from control average
    score = (biomarker_values - control_average).sum(axis=1)

    return score.reindex(counts.columns)

def compare_score(score: pd.Series, meta: pd.DataFrame) -> list[str]:
    table = pd.DataFrame({
        "my_score": score,
        "condition": meta["condition"],
        "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
        "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
    })
    table.to_csv(OUT / "biomarker_score.csv")
    from scipy.stats import spearmanr

    rows = []
    for var in [config.SCORE_COL] + [v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL]:
        other = pd.to_numeric(meta[var], errors="coerce")
        both = score.notna() & other.notna()

        rho, p_value = spearmanr(score[both], other[both])

        rows.append({
            "variable": var.replace("char:", ""),
            "n": int(both.sum()),
            "spearman": round(rho, 3),
            "p_value": p_value
        })
    corr = pd.DataFrame(rows)
    corr.to_csv(OUT / "score_correlations.csv", index=False)

    fig, ax = plt.subplots(figsize=(5, 5))
    for group, part in table.dropna(subset=["deposited_score"]).groupby("deposited_group"):
        ax.scatter(part["deposited_score"], part["my_score"], s=30, label=f"group {int(group)}")
    ax.set_xlabel("score deposited on GEO (rnaseq.score)")
    ax.set_ylabel("my score")
    ax.legend(fontsize=7, title="authors' group")
    fig.tight_layout()
    fig.savefig(OUT / "score_mine_vs_deposited.png", dpi=150)
    plt.close(fig)
    by_group = table.groupby(table["deposited_group"].fillna(0).astype(int))["my_score"]
    return (["[score] Spearman of my score with the deposited variables:", corr.to_string(index=False),
             "[score] my score by authors' group (0 = control): min, median, max",
             by_group.agg(["count", "min", "median", "max"]).round(2).to_string()])


def compare_claims(res: pd.DataFrame, claims: pd.DataFrame, symbol_to_id: dict[str, str]) -> pd.DataFrame:
    lookup = res.copy()
    lookup.index = lookup.index.to_series().astype(str).str.split(".").str[0]
    lookup = lookup[~lookup.index.duplicated()]
    rows = []
    for _, c in claims.iterrows():
        gene = str(c["gene"]).strip()
        g = symbol_to_id.get(gene, gene.split(".")[0])
        if g not in lookup.index:
            rows.append({**c.to_dict(), "found_in_my_results": False})
            continue
        h = lookup.loc[g]
        my_dir = "up" if h["log2FoldChange"] > 0 else "down"
        rows.append({
            **c.to_dict(),
            "found_in_my_results": True,
            "my_log2FC": round(float(h["log2FoldChange"]), 3),
            "my_padj": h["padj"],
            "my_significant": bool(h["padj"] < ALPHA) if pd.notna(h["padj"]) else False,
            "my_direction": my_dir,
            "direction_agrees": my_dir == str(c.get("direction_in_paper", "")).strip().lower(),
        })
    return pd.DataFrame(rows)

def compare_progressive_claims(claims, symbol_to_id):
    genes = claims[claims["claim_id"].isin(["C4", "C5"])].copy()
    results = genes[["claim_id", "gene", "direction_in_paper"]].copy()

    for group in ["G2", "G3", "G4"]:
        path = config.RESULTS / "step3_de_with_batch" / f"de_{group}_vs_Control.csv"
        de = pd.read_csv(path, index_col=0)
        de.index = de.index.astype(str).str.split(".").str[0]
        de = de[~de.index.duplicated()]

        log2fc = []
        padj = []

        for gene in results["gene"]:
            gene_id = str(symbol_to_id.get(gene, gene)).split(".")[0]

            if gene_id in de.index:
                log2fc.append(de.loc[gene_id, "log2FoldChange"])
                padj.append(de.loc[gene_id, "padj"])
            else:
                log2fc.append(float("nan"))
                padj.append(float("nan"))

        results[f"{group}_log2FC"] = log2fc
        results[f"{group}_padj"] = padj

    results["progressive"] = (
        (results["G2_log2FC"] < results["G3_log2FC"]) &
        (results["G3_log2FC"] < results["G4_log2FC"])
    )

    results.to_csv(OUT / "progressive_expression_C4_C5.csv", index=False)

    return [
        f"[C4/C5] genes assessed: {len(results)}",
        f"[C4/C5] progressively increasing: {results['progressive'].sum()}",
        f"[C4/C5] significant in G2: {(results['G2_padj'] < ALPHA).sum()}",
        f"[C4/C5] significant in G3: {(results['G3_padj'] < ALPHA).sum()}",
        f"[C4/C5] significant in G4: {(results['G4_padj'] < ALPHA).sum()}",
    ]

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    summary: list[str] = []
    gene_names = pd.read_csv(config.GENE_NAMES)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]

    # Part A
    score = biomarker_score(counts, meta, gene_names)
    if score is None:
        summary.append("[score] biomarker_score() is not written yet: part A skipped")
    else:
        summary += compare_score(score.reindex(meta.index), meta)

    # Part B
    claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
    claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
    if claims.empty:
        summary.append("[claims] paper/paper_claims.csv has no gene rows yet: part B skipped")
    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    for de_file in sorted((config.RESULTS / "step3_de_with_batch").glob("de_*.csv")) if not claims.empty else []:
        tag = de_file.stem.removeprefix("de_")
        mine = claims[claims["my_contrast"].fillna("").str.strip() == tag]
        if mine.empty:
            continue
        table = compare_claims(pd.read_csv(de_file, index_col=0), mine, symbol_to_id)
        table.to_csv(OUT / f"claims_vs_results_{tag}.csv", index=False)
        found = table[table["found_in_my_results"]]
        summary += [
            f"[{tag}] claimed genes: {len(table)}  found in my results: {len(found)}",
            f"[{tag}] significant in my results (padj < {ALPHA}): {int(found.get('my_significant', pd.Series(dtype=bool)).sum())}",
            f"[{tag}] same direction as the paper: {int(found.get('direction_agrees', pd.Series(dtype=bool)).sum())}",
        ]
    summary += compare_progressive_claims(claims, symbol_to_id)

    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
