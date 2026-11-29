"""Step 4: compare your analysis with what the paper reports.

Part A, the biomarker score. The paper scores each biopsy from four DUX4 target genes
and deposits that score and the resulting group on GEO. `biomarker_score` implements
the paper's formula using DESeq2 median-of-ratios size-factor normalization followed by
log2(norm + 1) as a Python substitute for R DESeq2's rlog transformation; the script then
compares this score with the deposited score and with the MRI and pathology variables.

Part B, the claims. Joins the curated gene claims in paper/paper_claims.csv with the
Step 3 differential expression tables.

Part C, coded reproducibility scorecard. Aggregates quantitative reproducibility metrics
across GEO metadata completeness, biomarker score concordance, batch-design stability,
and paper-claim replication into results/step4_comparison/reproducibility_metrics.csv.

Inputs:
  data/raw/<counts>, data/processed/metadata.csv, data/processed/gene_names.csv
  results/step3_de/de_*.csv, results/step3_de/design_comparison.csv, paper/paper_claims.csv
Outputs (results/step4_comparison/):
  biomarker_score.csv                 your score next to the authors' score and group
  score_mine_vs_deposited.png
  score_correlations.csv              Spearman of your score with the deposited variables
  score_mri_summary.csv               MRI-normal vs STIR+ comparison (reproducing Fig. 2)
  claims_vs_results_<contrast>.csv    each claimed gene with your padj, log2FC, direction check
  reproducibility_metrics.csv         coded quantitative reproducibility scorecard
  summary.txt

Run:  uv run python scripts/step4_compare_with_paper.py
"""

from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05


def _deseq2_size_factors(counts: pd.DataFrame) -> pd.Series:
    """Median-of-ratios size factors (Love et al. 2014 / DESeq2)."""
    pos = counts[(counts > 0).all(axis=1)]
    log_geo = np.log(pos).mean(axis=1)
    log_ratios = np.log(pos).sub(log_geo, axis=0)
    return np.exp(log_ratios.median(axis=0))


def biomarker_score(
    counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame
) -> pd.Series:
    """Reproduction of Wang et al. (2019) four-gene FSHD biomarker score.

    Paper Methods ("RNA-Seq analysis"):
      "Using DESeq2's regularized log2 scaling on the biomarkers... The FSHD score is
      evaluated by taking the sum of the four biomarkers' log2 difference from the control
      average."

    Substitute for R DESeq2 rlog (unavailable in PyDESeq2):
      DESeq2 median-of-ratios size-factor normalization across all genes in `counts`,
      followed by log2(normalized_count + 1) on the four biomarkers (LEUTX, KHDC1L,
      PRAMEF2, TRIM43), then summed as (sample_i - mean_controls) across the four genes.
    """
    sym_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id"]))
    bm_ids = [sym_to_id[sym] for sym in config.BIOMARKERS]
    size_factors = _deseq2_size_factors(counts)
    norm_bm = counts.loc[bm_ids].div(size_factors, axis=1)
    log2_bm = np.log2(norm_bm + 1.0)
    ctrl_mask = meta.loc[counts.columns, "condition"] == config.REFERENCE_LEVEL
    ctrl_mean = log2_bm.loc[:, ctrl_mask].mean(axis=1)
    score = log2_bm.sub(ctrl_mean, axis=0).sum(axis=0)
    score.name = "my_score"
    return score


def compare_score(score: pd.Series, meta: pd.DataFrame) -> tuple[list[str], dict[str, float]]:
    table = pd.DataFrame({
        "my_score": score,
        "condition": meta["condition"],
        "deposited_score": pd.to_numeric(meta[config.SCORE_COL], errors="coerce"),
        "deposited_group": pd.to_numeric(meta[config.GROUP_COL], errors="coerce"),
    })
    table.to_csv(OUT / "biomarker_score.csv")

    rows = []
    corr_vars = [config.SCORE_COL] + [v for v in config.PATHOLOGY_VARS if v != config.SCORE_COL]
    for var in corr_vars:
        other = pd.to_numeric(meta[var], errors="coerce")
        both = score.notna() & other.notna()
        res = stats.spearmanr(score[both], other[both])
        rows.append({
            "variable": var.replace("char:", ""),
            "n": int(both.sum()),
            "spearman": round(float(res.statistic), 4),
            "pvalue": float(res.pvalue),
        })
    corr = pd.DataFrame(rows)
    # Bonferroni adjustment across the 7 non-score pathology/MRI variables tested here.
    n_tests = len(corr) - 1
    corr["pvalue_bonferroni_7vars"] = (corr["pvalue"] * n_tests).clip(upper=1.0)
    corr.to_csv(OUT / "score_correlations.csv", index=False)

    # MRI-normal (STIR == 0 and T1 == 0) vs STIR+ (STIR > 0) comparison (paper Fig. 2).
    fshd = meta["condition"] == "FSHD"
    stir = pd.to_numeric(meta["char:stir"], errors="coerce")
    t1 = pd.to_numeric(meta["char:t1"], errors="coerce")
    mri_norm = fshd & (stir == 0) & (t1 == 0)
    stir_pos = fshd & (stir > 0)
    u_res = stats.mannwhitneyu(score[stir_pos], score[mri_norm], alternative="two-sided")
    t_res = stats.ttest_ind(score[stir_pos], score[mri_norm], equal_var=False)
    mri_summary = pd.DataFrame([
        {
            "subset": "MRI_normal (STIR=0 & T1=0)",
            "n": int(mri_norm.sum()),
            "my_score_mean": round(float(score[mri_norm].mean()), 3),
            "my_score_sd": round(float(score[mri_norm].std()), 3),
            "deposited_score_mean": round(float(table.loc[mri_norm, "deposited_score"].mean()), 3),
            "deposited_score_sd": round(float(table.loc[mri_norm, "deposited_score"].std()), 3),
            "mannwhitney_p": float(u_res.pvalue),
            "welch_t_p": float(t_res.pvalue),
        },
        {
            "subset": "STIR_positive (STIR>0)",
            "n": int(stir_pos.sum()),
            "my_score_mean": round(float(score[stir_pos].mean()), 3),
            "my_score_sd": round(float(score[stir_pos].std()), 3),
            "deposited_score_mean": round(float(table.loc[stir_pos, "deposited_score"].mean()), 3),
            "deposited_score_sd": round(float(table.loc[stir_pos, "deposited_score"].std()), 3),
            "mannwhitney_p": float(u_res.pvalue),
            "welch_t_p": float(t_res.pvalue),
        },
    ])
    mri_summary.to_csv(OUT / "score_mri_summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(5.5, 5))
    for group, part in table.dropna(subset=["deposited_score"]).groupby("deposited_group"):
        ax.scatter(part["deposited_score"], part["my_score"], s=35, label=f"group {int(group)}")
    r_dep = float(corr.loc[corr["variable"] == "rnaseq.score", "spearman"].iloc[0])
    ax.set_xlabel("score deposited on GEO (rnaseq.score, DESeq2 rlog)")
    ax.set_ylabel("my score (DESeq2 size-factor log2(x+1))")
    ax.set_title(f"Recomputed vs deposited 4-gene score (Spearman r = {r_dep:.4f})", fontsize=9)
    ax.legend(fontsize=8, title="authors' group")
    fig.tight_layout()
    fig.savefig(OUT / "score_mine_vs_deposited.png", dpi=150)
    plt.close(fig)

    by_group = table.groupby(table["deposited_group"].fillna(0).astype(int))["my_score"]
    agg = by_group.agg(["count", "min", "median", "max"]).round(2)

    # Check whether groups 1 < 2 < 3 < 4 are separated with zero range overlap by my_score.
    fshd_agg = agg.loc[[1, 2, 3, 4]]
    monotonic_pairs = sum(
        float(fshd_agg.loc[g, "max"]) < float(fshd_agg.loc[g + 1, "min"]) for g in [1, 2, 3]
    )
    score_metrics = {
        "score_spearman_vs_geo": r_dep,
        "group_boundary_separation": monotonic_pairs / 3.0,
        "stir_pos_groups2to4_frac": float((table.loc[stir_pos, "deposited_group"] >= 2).mean()),
    }
    lines = [
        "[score] Spearman of my score with the deposited variables:",
        corr.to_string(index=False),
        "[score] my score by authors' group (0 = control): min, median, max",
        agg.to_string(),
        "[score] MRI-normal vs STIR+ summary:",
        mri_summary.to_string(index=False),
    ]
    return lines, score_metrics


def compare_claims(
    res: pd.DataFrame, claims: pd.DataFrame, symbol_to_id: dict[str, str]
) -> pd.DataFrame:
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


def compute_reproducibility_metrics(
    meta: pd.DataFrame,
    score_metrics: dict[str, float],
    claim_tables: dict[str, pd.DataFrame],
) -> tuple[pd.DataFrame, list[str]]:
    """Coded quantitative reproducibility scorecard (feeds Report Part 2)."""
    rows = []

    # 1. GEO covariate completeness in Controls vs FSHD (across all char:* columns).
    char_cols = [c for c in meta.columns if c.startswith("char:")]
    ctrl_comp = float(meta.loc[meta["condition"] == config.REFERENCE_LEVEL, char_cols].notna().mean().mean())
    fshd_comp = float(meta.loc[meta["condition"] != config.REFERENCE_LEVEL, char_cols].notna().mean().mean())
    rows.append({
        "metric": "geo_metadata_completeness_controls",
        "value": round(ctrl_comp, 4),
        "scale": "0 to 1",
        "notes": f"Fraction of non-missing char:* entries across {len(char_cols)} GEO fields in Controls (vs {fshd_comp:.3f} in FSHD)",
    })
    rows.append({
        "metric": "geo_metadata_completeness_fshd",
        "value": round(fshd_comp, 4),
        "scale": "0 to 1",
        "notes": f"Fraction of non-missing char:* entries across {len(char_cols)} GEO fields in FSHD",
    })

    # 2. Biomarker score rank concordance & group separability.
    rows.append({
        "metric": "biomarker_score_spearman_vs_geo",
        "value": round(score_metrics["score_spearman_vs_geo"], 4),
        "scale": "-1 to 1",
        "notes": "Spearman correlation between recomputed DESeq2-norm log2(x+1) score and GEO rnaseq.score (n=34 FSHD)",
    })
    rows.append({
        "metric": "biomarker_group_boundary_separation",
        "value": round(score_metrics["group_boundary_separation"], 4),
        "scale": "0 to 1",
        "notes": "Fraction of adjacent group boundaries (G1<G2, G2<G3, G3<G4) with zero score overlap",
    })

    # 3. Design stability across batch adjustment (from Step 3 design_comparison.csv).
    comp_path = config.RESULTS / "step3_de" / "design_comparison.csv"
    if comp_path.exists():
        comp = pd.read_csv(comp_path)
        for _, r in comp.iterrows():
            rows.append({
                "metric": f"design_jaccard_{r['contrast']}",
                "value": round(float(r["jaccard"]), 4),
                "scale": "0 to 1",
                "notes": f"Jaccard overlap of padj<0.05 genes between ~factor and ~batch+factor (LFC Spearman={r['lfc_spearman']:.3f})",
            })

    # 4. Paper gene-claim reproduction rates per contrast.
    for tag, tbl in claim_tables.items():
        found = tbl[tbl["found_in_my_results"]]
        if found.empty:
            continue
        dir_rate = float(found["direction_agrees"].mean())
        sig_dir_rate = float((found["direction_agrees"] & found["my_significant"]).mean())
        rows.append({
            "metric": f"claims_direction_agreement_{tag}",
            "value": round(dir_rate, 4),
            "scale": "0 to 1",
            "notes": f"{int(found['direction_agrees'].sum())}/{len(found)} claimed genes match direction in {tag}",
        })
        rows.append({
            "metric": f"claims_sig_and_direction_{tag}",
            "value": round(sig_dir_rate, 4),
            "scale": "0 to 1",
            "notes": f"{int((found['direction_agrees'] & found['my_significant']).sum())}/{len(found)} claimed genes are padj<{ALPHA} with matching direction in {tag}",
        })

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "reproducibility_metrics.csv", index=False)
    return df, ["", "[reproducibility] Coded reproducibility scorecard:", df.to_string(index=False)]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    summary: list[str] = []
    gene_names = pd.read_csv(config.GENE_NAMES)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]

    # Part A
    score = biomarker_score(counts, meta, gene_names)
    score_lines, score_metrics = compare_score(score.reindex(meta.index), meta)
    summary += score_lines + [""]

    # Part B
    claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
    claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    claim_tables: dict[str, pd.DataFrame] = {}
    for de_file in sorted((config.RESULTS / "step3_de").glob("de_*.csv")) if not claims.empty else []:
        tag = de_file.stem.removeprefix("de_")
        mine = claims[claims["my_contrast"].fillna("").str.strip().isin(["", tag])]
        if mine.empty:
            continue
        table = compare_claims(pd.read_csv(de_file, index_col=0), mine, symbol_to_id)
        table.to_csv(OUT / f"claims_vs_results_{tag}.csv", index=False)
        claim_tables[tag] = table
        found = table[table["found_in_my_results"]]
        n_sig = int(found.get("my_significant", pd.Series(dtype=bool)).sum())
        n_dir = int(found.get("direction_agrees", pd.Series(dtype=bool)).sum())
        n_both = int((found["my_significant"] & found["direction_agrees"]).sum())
        summary += [
            f"[{tag}] claimed genes: {len(table)}  found in my results: {len(found)}  "
            f"sig (padj<{ALPHA}): {n_sig}  same direction: {n_dir}  sig+same direction: {n_both}",
        ]

    # Part C: coded reproducibility scorecard
    _, repro_lines = compute_reproducibility_metrics(meta, score_metrics, claim_tables)
    summary += repro_lines

    (OUT / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
