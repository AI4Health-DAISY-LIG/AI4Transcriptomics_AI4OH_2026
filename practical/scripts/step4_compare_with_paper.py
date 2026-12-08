"""Step 4: compare your analysis with what the paper reports.

Part A, the biomarker score. The paper scores each biopsy from four DUX4 target genes
and deposits that score and the resulting group on GEO. The script compares your score
with the deposited one and with the MRI and pathology variables.

Part B, the claims. You fill paper/paper_claims.csv; the script joins each claimed gene
with your differential expression results and ranks the DE designs by agreement.

Modules:
  step4_common.py    output folder and significance threshold
  step4_score.py     biomarker score and comparison with GEO
  step4_stir.py      STIR MRI statistics and plot
  step4_claims.py    join paper claims with DE results
  step4_metrics.py   agreement metrics
  step4_ranking.py   ranking of DE designs
  step4_targets.py   DUX4 target genes in G3 and G4

Inputs:
  data/raw/<counts>, data/processed/metadata.csv, data/processed/gene_names.csv
  results/step3_de/de_*.csv, paper/paper_claims.csv
Outputs (results/step4_comparison/):
  biomarker_score.csv, score_mine_vs_deposited.png, score_correlations.csv
  Stir_plot.png, claims_vs_results_<contrast>.csv
  method_comparison_ranked.csv, method_overall_ranking.csv
  dux4_targets_G3_G4.csv, summary.txt

Run:  uv run python scripts/step4_compare_with_paper.py
"""

from __future__ import annotations

import pandas as pd

import config
from step4_common import OUT
from step4_fshd_clustering import biomarker_vst, compare_clusters
from step4_ranking import evaluate_de_methods
from step4_score import biomarker_score, compare_score
from step4_stir import plot_stir_comparison
from step4_targets import compare_target_genes


def run_score_part(
    counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame
) -> list[str]:
    """Part A: score, clustering and STIR comparison."""
    score = biomarker_score(counts, meta, gene_names).reindex(meta.index)
    lines = compare_score(score, meta)

    # Clustering and STIR comparison on FSHD biopsies only. The controls still
    # define the VST fit and the score baseline.
    is_control = meta["condition"].str.lower().str.contains("control")
    fshd = meta.index[~is_control]
    values = biomarker_vst(counts, meta, gene_names)
    text, clustered = compare_clusters(values[fshd], meta.loc[fshd].copy(), OUT)
    lines.append(f"[cluster] FSHD biopsies only (n={len(fshd)}), controls excluded")
    lines += text

    plot_stir_comparison(
        score.loc[fshd],
        meta.loc[fshd].assign(my_group=clustered["my_group"]),
        stir_col="char:stir",
        cluster_col="my_group",
        save_path=OUT / "Stir_plot.png",
        text=lines,
    )

    return lines


def run_claims_part(gene_names: pd.DataFrame) -> list[str]:
    """Part B: paper claims against every DE design."""
    claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
    claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
    if claims.empty:
        return ["[claims] paper/paper_claims.csv has no gene rows yet: part B skipped"]

    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    _, lines = evaluate_de_methods(claims, symbol_to_id)
    return lines


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gene_names = pd.read_csv(config.GENE_NAMES)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)[meta.index]

    summary = run_score_part(counts, meta, gene_names)
    summary += run_claims_part(gene_names)
    summary += compare_target_genes()

    (OUT / "summary.txt").write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print("\nNext: fill worksheets/step4_comparison.md, then write your report")


if __name__ == "__main__":
    main()
