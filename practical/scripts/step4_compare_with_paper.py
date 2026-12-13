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
  summary.txt

Run:  uv run python scripts/step4_compare_with_paper.py
"""

from __future__ import annotations

import numpy as np

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05




def biomarker_score(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    gene_names: pd.DataFrame
) -> pd.Series:
    """Calculate the four-gene relative DUX4 biomarker score.

    Substitute for DESeq2 rlog: log2(CPM + 1).
    """

    annotation = gene_names.copy()
    annotation["gene_id_noversion"] = (
        annotation["gene_id_noversion"].astype(str)
    )

    count_data = counts.copy()
    count_data.index = (
        count_data.index.astype(str).str.split(".").str[0]
    )

    library_sizes = count_data.sum(axis=0)
    cpm = count_data.div(library_sizes, axis=1) * 1_000_000
    log_expression = np.log2(cpm + 1)

    control_samples = meta.index[
        meta["condition"] == config.REFERENCE_LEVEL
    ]

    relative_expression = []

    for gene in config.BIOMARKERS:
        matching = annotation.loc[
            annotation["gene_name"] == gene,
            "gene_id_noversion"
        ]

        if matching.empty:
            raise ValueError(f"Gene not found: {gene}")

        gene_id = matching.iloc[0]

        if gene_id not in log_expression.index:
            raise ValueError(f"Gene missing from counts: {gene}")

        expression = log_expression.loc[gene_id]
        control_mean = expression.loc[control_samples].mean()

        relative_expression.append(expression - control_mean)

    score = pd.concat(relative_expression, axis=1).sum(axis=1)
    score.name = "biomarker_score"

    return score.reindex(counts.columns)




def compare_score(score: pd.Series, meta: pd.DataFrame) -> list[str]:
    table = pd.DataFrame({
        "my_score": score,
        "condition": meta["condition"],
        "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
        "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
    })
    table.to_csv(OUT / "biomarker_score.csv")
    rows = []
    for var in [config.SCORE_COL] + [v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL]:
        other = pd.to_numeric(meta[var], errors="coerce")
        both = score.notna() & other.notna()
        rows.append({"variable": var.replace("char:", ""), "n": int(both.sum()),
                     "spearman": round(score[both].corr(other[both], method="spearman"), 3)})
    corr = pd.DataFrame(rows)
    corr.to_csv(OUT / "score_correlations.csv", index=False)
    
    # Compare STIR-positive and MRI-normal FSHD biopsies
    stir = pd.to_numeric(meta["char:stir"], errors="coerce")
    t1 = pd.to_numeric(meta["char:t1"], errors="coerce")

    fshd = meta["condition"] == "FSHD"

    stir_positive = fshd & (stir > 0)
    mri_normal = fshd & (stir == 0) & (t1 == 0)

    # DUX4 target expression: authors' groups 2, 3 and 4
    expresses_dux4 = table["deposited_group"].isin([2, 3, 4])

    stir_total = int(stir_positive.sum())
    stir_expressing = int((stir_positive & expresses_dux4).sum())

    normal_mean = score[mri_normal].mean()
    normal_sd = score[mri_normal].std()

    stir_mean = score[stir_positive].mean()
    stir_sd = score[stir_positive].std()

    stir_summary = [
        "[MRI/STIR] STIR-positive biopsies expressing DUX4 targets:",
        f"{stir_expressing}/{stir_total}",
        "[MRI/STIR] Mean biomarker score:",
        f"MRI-normal: {normal_mean:.3f} (SD={normal_sd:.3f}, n={int(mri_normal.sum())})",
        f"STIR-positive: {stir_mean:.3f} (SD={stir_sd:.3f}, n={stir_total})",
    ]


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
    return (["[score] Spearman of my score with the deposited variables:",
         corr.to_string(index=False),
         "[score] my score by authors' group (0 = control): min, median, max",
         by_group.agg(["count", "min", "median", "max"]).round(2).to_string()]
        + stir_summary)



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
    
    de_directories = [
        config.RESULTS / "step3_de_with_batch",
        config.RESULTS / "step3_de_without_batch",
    ]

    for de_dir in de_directories:
        for de_file in sorted(de_dir.glob("de_*.csv")) if not claims.empty else []:
            tag = f"{de_dir.name}_{de_file.stem.removeprefix('de_')}"
            mine = claims[
                claims["my_contrast"].fillna("").str.strip().isin(
                    ["", de_file.stem.removeprefix("de_")]
                )
            ]

            if mine.empty:
                continue

            table = compare_claims(
                pd.read_csv(de_file, index_col=0),
                mine,
                symbol_to_id
            )
            table.to_csv(
                OUT / f"claims_vs_results_{tag}.csv",
                index=False
            )

            found = table[table["found_in_my_results"]]
            summary += [
                f"[{tag}] claimed genes: {len(table)}  found: {len(found)}",
                f"[{tag}] significant: {int(found.get('my_significant', pd.Series(dtype=bool)).sum())}",
                f"[{tag}] same direction: {int(found.get('direction_agrees', pd.Series(dtype=bool)).sum())}",
            ]

    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
