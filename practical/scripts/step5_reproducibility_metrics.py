"""Step 5: reproducibility metrics for Part 2 of the report.

Inputs:  data/raw/<counts>, data/processed/*.csv, results/step3_de/, results/step4_comparison/,
         paper/analysis_parameters.csv, worksheets/fair_score.md
Outputs (results/step5_reproducibility/):
  metrics.csv          one row per metric: definition, value, source file
  mri_comparison.csv   Figure 2: score in MRI-normal and STIR+ muscles, mine and the deposited one
  lost_sample.csv      DE counts with 43 samples and without 01-0022-1 (the join on sample_id)
  authors_rule.csv     DE counts per group with the filter, design and cut-offs of the authors' code

Run after step 4:  uv run python scripts/step5_reproducibility_metrics.py
"""

from __future__ import annotations

import re

import config
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats

OUT = config.RESULTS / "step5_reproducibility"
STEP3 = config.RESULTS / "step3_de"
STEP4 = config.RESULTS / "step4_comparison"
ALPHA = 0.05
LOST_SAMPLE = "01-0022-1"


def deseq(counts: pd.DataFrame, meta: pd.DataFrame, design: str) -> pd.DataFrame:
    """FSHD vs Control results for one design; counts are genes x samples."""
    dds = DeseqDataSet(counts=counts.T.round().astype(int), metadata=meta, design=design, quiet=True)
    dds.deseq2()
    res = DeseqStats(dds, contrast=["condition", "FSHD", config.REFERENCE_LEVEL], alpha=ALPHA, quiet=True)
    res.summary()
    return res.results_df


def mri_comparison(meta: pd.DataFrame, score: pd.DataFrame) -> pd.DataFrame:
    """Figure 2. MRI-normal means no STIR signal AND no T1 change (the paper's 10 muscles)."""
    stir = pd.to_numeric(meta["char:stir"], errors="coerce")
    t1 = pd.to_numeric(meta["char:t1"], errors="coerce")
    normal, positive = (stir == 0) & (t1 == 0), stir > 0
    rows = []
    for name in ["deposited_score", "my_score"]:
        a, b = score.loc[normal, name], score.loc[positive, name]
        rho = stats.spearmanr(score.loc[stir.notna(), name], stir.dropna())
        rows.append({"score": name, "n_normal": len(a), "mean_normal": a.mean(), "sd_normal": a.std(),
                     "n_stir_pos": len(b), "mean_stir_pos": b.mean(), "sd_stir_pos": b.std(),
                     "mannwhitney_p": stats.mannwhitneyu(a, b).pvalue,
                     "spearman_stir": rho.statistic, "spearman_p": rho.pvalue})
    return pd.DataFrame(rows)


def lost_sample(filtered: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """What the default join on sample_id costs: refit the main design without 01-0022-1."""
    rows, kept = [], {}
    for label, columns in [("43 samples", filtered.columns),
                           ("42 samples", filtered.columns.drop(LOST_SAMPLE))]:
        res = deseq(filtered[columns], meta.loc[columns, ["condition", "batch"]], "~ batch + condition")
        kept[label] = set(res.index[res["padj"] < ALPHA])
        rows.append({"run": label, "significant_genes": len(kept[label])})
    table = pd.DataFrame(rows)
    table["shared_with_43"] = [len(kept[k] & kept["43 samples"]) for k in table["run"]]
    return table


def authors_rule(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Authors' code: > 20 counts in total, one group and the controls, no batch, |log2FC| >= 2."""
    expressed = counts.loc[counts.sum(axis=1) > 20]
    rank = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    rows = []
    for group in [1, 2, 3, 4]:
        keep = meta.index[(rank == group) | (meta["condition"] == config.REFERENCE_LEVEL)]
        res = deseq(expressed[keep], meta.loc[keep, ["condition"]], "~ condition")
        sig = res["padj"] < ALPHA
        rows.append({"group": group, "padj_only": int(sig.sum()),
                     "padj_and_lfc2": int((sig & (res["log2FoldChange"].abs() >= 2)).sum())})
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    meta["batch"] = meta["char:batch"].astype(str)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]
    filtered = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
    score = pd.read_csv(STEP4 / "biomarker_score.csv", index_col=0).loc[meta.index]

    mri = mri_comparison(meta, score)
    mri.round(5).to_csv(OUT / "mri_comparison.csv", index=False)
    lost = lost_sample(filtered, meta)
    lost.to_csv(OUT / "lost_sample.csv", index=False)
    rule = authors_rule(counts, meta)
    rule.to_csv(OUT / "authors_rule.csv", index=False)

    corr = pd.read_csv(STEP4 / "score_correlations.csv", index_col="variable")["spearman"]
    design = pd.read_csv(STEP3 / "design_comparison.csv", index_col="contrast")
    union = design[["in_both", "without_batch_only", "with_batch_only"]].sum(axis=1)
    jaccard = design["in_both"] / union
    params = pd.read_csv(config.ROOT / "paper" / "analysis_parameters.csv")
    n, paper = len(params), params["stated_in_paper"] == "yes"
    either = paper | (params["in_authors_code"] == "yes")
    fair = re.search(r"\*\*Total\*\* \| \| \*\*(\d+)/30\*\*",
                     (config.ROOT / "worksheets" / "fair_score.md").read_text(encoding="utf-8")).group(1)

    rows = [("score_agreement", "Spearman, my score vs deposited score", corr["rnaseq.score"])]
    for tag in ["G1_vs_Control", "G2_vs_Control", "G3_vs_Control", "G4_vs_Control"]:
        c = pd.read_csv(STEP4 / f"claims_vs_results_{tag}.csv")
        c = c[c["claim_id"].isin(["C4", "C5"])]  # genes of Figures 4 and 5, not the circular biomarkers
        hit = c["my_significant"] & c["direction_agrees"]
        rows.append((f"claims_recovered_{tag}", "Figure 4 and 5 genes up with padj < 0.05", f"{hit.sum()}/{len(c)}"))
    rows += [(f"design_stability_{t}", "Jaccard index of the gene lists with and without batch", round(v, 2))
             for t, v in jaccard.items()]
    rows += [("parameters_in_paper", "analysis parameters stated in the paper", f"{paper.sum()}/{n}"),
             ("parameters_in_paper_or_code", "same, with the authors' GitHub code", f"{either.sum()}/{n}"),
             ("fair_score", "total of worksheets/fair_score.md", f"{fair}/30")]
    metrics = pd.DataFrame(rows, columns=["metric", "definition", "value"])
    metrics.to_csv(OUT / "metrics.csv", index=False)
    for table in (metrics, mri.round(4), lost, rule):
        print(table.to_string(index=False), "\n")


if __name__ == "__main__":
    main()
