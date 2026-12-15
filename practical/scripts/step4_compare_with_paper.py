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

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05


def biomarker_score(counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame) -> pd.Series | None:
    """Reproduce the paper's 4-gene FSHD biomarker score using PyDESeq2 VST.

    Wang et al. (2019) compute DESeq2's regularized log2 transformation (rlog) on the
    four biomarkers (LEUTX, KHDC1L, PRAMEF2, TRIM43) and sum each sample's log2
    difference from the control mean. Because PyDESeq2 does not implement rlog, we use
    PyDESeq2's Variance Stabilizing Transformation (VST, blind to condition/batch via
    intercept-only design "~ 1", on genes with non-zero total counts), which is DESeq2's
    other variance-stabilized log2-scale transformation.
    """
    nonzero = counts.loc[counts.sum(axis=1) > 0]
    x = nonzero.T.round().astype(int)
    dummy_meta = pd.DataFrame({"intercept": ["all"] * x.shape[0]}, index=x.index)
    dds = DeseqDataSet(counts=x, metadata=dummy_meta, design="~ 1", quiet=True)
    dds.vst_fit()
    vst = pd.DataFrame(dds.vst_transform(), index=x.index, columns=x.columns).T  # genes x samples

    # Map biomarker symbols to GENCODE gene_ids present in counts.
    vst_noversion = vst.copy()
    vst_noversion.index = vst_noversion.index.to_series().astype(str).str.split(".").str[0]
    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    bio_ids = [symbol_to_id[g] for g in config.BIOMARKERS]
    missing = [g for g, gid in zip(config.BIOMARKERS, bio_ids) if gid not in vst_noversion.index]
    if missing:
        raise ValueError(f"Biomarker genes missing from VST matrix: {missing}")

    bio_expr = vst_noversion.loc[bio_ids]
    ctrl_mask = meta.loc[counts.columns, "condition"] == config.REFERENCE_LEVEL
    ctrl_mean = bio_expr.loc[:, ctrl_mask].mean(axis=1)
    score = bio_expr.sub(ctrl_mean, axis=0).sum(axis=0)
    return score.reindex(counts.columns)


def compare_score(score: pd.Series, meta: pd.DataFrame) -> list[str]:
    table = pd.DataFrame({
        "my_score": score,
        "condition": meta["condition"],
        "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
        "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
        "stir": pd.to_numeric(meta["char:stir"], errors="coerce"),
        "t1": pd.to_numeric(meta["char:t1"], errors="coerce"),
    })
    table.to_csv(OUT / "biomarker_score.csv")
    rows = []
    dep = table["deposited_score"]
    for var in [config.SCORE_COL] + [v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL]:
        other = pd.to_numeric(meta[var], errors="coerce")
        both = score.notna() & other.notna()
        both_dep = dep.notna() & other.notna()
        rows.append({
            "variable": var.replace("char:", ""),
            "n": int(both.sum()),
            "spearman": round(score[both].corr(other[both], method="spearman"), 3),
            "deposited_spearman": round(dep[both_dep].corr(other[both_dep], method="spearman"), 3),
        })
    corr = pd.DataFrame(rows)
    corr.to_csv(OUT / "score_correlations.csv", index=False)

    fig, ax = plt.subplots(figsize=(5, 5))
    for group, part in table.dropna(subset=["deposited_score"]).groupby("deposited_group"):
        ax.scatter(part["deposited_score"], part["my_score"], s=30, label=f"group {int(group)}")
    ax.set_xlabel("score deposited on GEO (rnaseq.score)")
    ax.set_ylabel("my score (PyDESeq2 VST)")
    ax.legend(fontsize=7, title="authors' group")
    fig.tight_layout()
    fig.savefig(OUT / "score_mine_vs_deposited.png", dpi=150)
    plt.close(fig)

    by_group = table.groupby(table["deposited_group"].fillna(0).astype(int))["my_score"]
    fshd = table[table["condition"] == "FSHD"]
    mri_normal = fshd[(fshd["stir"] == 0) & (fshd["t1"] == 0)]
    stir_pos = fshd[fshd["stir"] > 0]
    mw_p = mannwhitneyu(mri_normal["my_score"], stir_pos["my_score"], alternative="two-sided").pvalue
    tt_p = ttest_ind(mri_normal["my_score"], stir_pos["my_score"], equal_var=False).pvalue
    stir_elevated_grp = int((stir_pos["deposited_group"] >= 2).sum())
    ctrl_max = float(table.loc[table["condition"] == config.REFERENCE_LEVEL, "my_score"].max())
    stir_above_ctrl = int((stir_pos["my_score"] > ctrl_max).sum())
    return (["[score] Spearman of my score with the deposited variables:", corr.to_string(index=False),
             "[score] my score by authors' group (0 = control): min, median, max",
             by_group.agg(["count", "min", "median", "max"]).round(2).to_string(),
             f"[score] MRI-normal FSHD (stir==0 & t1==0, n={len(mri_normal)}): "
             f"my_score mean={mri_normal['my_score'].mean():.2f} (SD {mri_normal['my_score'].std():.2f}), "
             f"deposited mean={mri_normal['deposited_score'].mean():.2f} (SD {mri_normal['deposited_score'].std():.2f})",
             f"[score] STIR+ FSHD (stir>0, n={len(stir_pos)}): "
             f"my_score mean={stir_pos['my_score'].mean():.2f} (SD {stir_pos['my_score'].std():.2f}), "
             f"deposited mean={stir_pos['deposited_score'].mean():.2f} (SD {stir_pos['deposited_score'].std():.2f})",
             f"[score] MRI-normal vs STIR+ tests on my_score: Mann-Whitney p={mw_p:.3g}, Welch t-test p={tt_p:.3g}",
             f"[score] STIR+ biopsies in authors' groups 2-4: {stir_elevated_grp}/{len(stir_pos)} "
             f"({100 * stir_elevated_grp / len(stir_pos):.1f}%); above control max ({ctrl_max:.2f}): "
             f"{stir_above_ctrl}/{len(stir_pos)} ({100 * stir_above_ctrl / len(stir_pos):.1f}%)"])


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
    for de_file in sorted((config.RESULTS / "step3_de").glob("de_*.csv")) if not claims.empty else []:
        tag = de_file.stem.removeprefix("de_")
        mine = claims[claims["my_contrast"].fillna("").str.strip().isin(["", tag])]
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
    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
