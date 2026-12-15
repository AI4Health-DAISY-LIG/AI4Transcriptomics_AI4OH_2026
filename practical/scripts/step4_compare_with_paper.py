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
from pydeseq2.preprocessing import deseq2_norm
from scipy.stats import mannwhitneyu

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402

OUT = config.RESULTS / "step4_comparison"
ALPHA = 0.05
DE_DIR = config.RESULTS / "step3_de"
DESIGN_DIRS = ["no_batch", "with_batch"]   # step 3 writes one folder per design
LFC_PAPER = 2.0   # authors' threshold, from the sheet names of Tables S4 to S10: "padj<0.05, LFC >=2"

# The 54 DUX4-regulated candidate biomarkers of the paper (Supplementary Table S2), GENCODE ids
# without version. The paper states 47 of them differ in group 3 and all 54 in group 4.
DUX4_54 = [
    "ENSG00000116726", "ENSG00000116721", "ENSG00000239810", "ENSG00000179172", "ENSG00000120952",
    "ENSG00000243073", "ENSG00000187545", "ENSG00000204510", "ENSG00000232423", "ENSG00000204505",
    "ENSG00000279169", "ENSG00000279804", "ENSG00000270601", "ENSG00000182330", "ENSG00000204501",
    "ENSG00000204481", "ENSG00000204480", "ENSG00000204479", "ENSG00000171872", "ENSG00000144010",
    "ENSG00000144015", "ENSG00000163286", "ENSG00000157765", "ENSG00000249156", "ENSG00000250386",
    "ENSG00000269466", "ENSG00000251360", "ENSG00000256980", "ENSG00000251258", "ENSG00000215372",
    "ENSG00000236217", "ENSG00000249910", "ENSG00000254764", "ENSG00000182053", "ENSG00000124900",
    "ENSG00000168930", "ENSG00000166013", "ENSG00000204455", "ENSG00000237706", "ENSG00000225581",
    "ENSG00000204449", "ENSG00000235268", "ENSG00000257951", "ENSG00000133101", "ENSG00000237247",
    "ENSG00000205718", "ENSG00000230522", "ENSG00000182315", "ENSG00000213921", "ENSG00000178928",
    "ENSG00000258873", "ENSG00000180532", "ENSG00000169548", "ENSG00000128253",
]


def biomarker_score(counts: pd.DataFrame, meta: pd.DataFrame, gene_names: pd.DataFrame) -> pd.Series | None:
    """Your reproduction of the paper's FSHD score, one value per sample of `counts`.

    counts      raw counts, genes (GENCODE ids) x samples
    meta        one row per sample, with `condition`
    gene_names  gene_id, gene_id_noversion, gene_name, gene_type

    TODO(student): read "RNA-Seq analysis" in the paper's Methods and implement the score
    for config.BIOMARKERS. The paper names a DESeq2 transformation that PyDESeq2 does not
    have: choose a substitute, and state it in worksheets/step4_comparison.md. Return a Series
    indexed like counts.columns.

    Paper, Methods, "RNA-Seq analysis": "Using DESeq2's regularized log2 scaling on the
    biomarkers [...] The FSHD score is evaluated by taking the sum of the four biomarkers'
    log2 difference from the control average."
    My implementation: PyDESeq2 has no rlog. Substitute: log2(normalised count + 1), with
    DESeq2's median-of-ratios size factors computed on all genes of all 43 samples. For each
    biomarker, subtract the mean over the 9 controls, then sum the four differences.
    """
    normed, _ = deseq2_norm(counts.T)                      # samples x genes
    ids = set(gene_names.loc[gene_names["gene_name"].isin(config.BIOMARKERS), "gene_id_noversion"])
    keep = [g for g in counts.index if str(g).split(".")[0] in ids]
    if len(keep) != len(config.BIOMARKERS):
        print(f"[warn] {len(keep)} of {len(config.BIOMARKERS)} biomarkers found in the counts")
    logn = np.log2(normed[keep] + 1)
    controls = meta["condition"] == config.REFERENCE_LEVEL
    diff = logn - logn.loc[controls[controls].index].mean(axis=0)
    return diff.sum(axis=1).reindex(counts.columns)


def mri_checks(score: pd.Series, meta: pd.DataFrame) -> list[str]:
    """The paper's MRI statements, recomputed with the deposited score and with mine."""
    f = meta["condition"] == "FSHD"
    stir = pd.to_numeric(meta["char:stir"], errors="coerce")
    t1 = pd.to_numeric(meta["char:t1"], errors="coerce")
    group = pd.to_numeric(meta[config.GROUP_COL], errors="coerce")
    deposited = pd.to_numeric(meta[config.SCORE_COL], errors="coerce")
    stir_pos = f & (stir > 0)
    normal = f & (stir == 0) & (t1 == 0)
    lines = [f"[mri] STIR+ biopsies: {int(stir_pos.sum())}; of which expressing DUX4 targets (group 2 to 4): "
             f"{int((stir_pos & (group >= 2)).sum())}",
             f"[mri] MRI-normal biopsies (STIR 0 and T1 0): {int(normal.sum())}"]
    for name, s in [("deposited", deposited), ("mine", score)]:
        a, b = s[normal].dropna(), s[stir_pos].dropna()
        p = mannwhitneyu(a, b).pvalue if len(a) and len(b) else float("nan")
        lines.append(f"[mri] {name} score: MRI-normal mean {a.mean():.2f} (SD {a.std():.2f}), "
                     f"STIR+ mean {b.mean():.2f} (SD {b.std():.2f}), Mann-Whitney p = {p:.3g}")
    return lines


def dux4_54_check() -> list[str]:
    """How many of the 54 DUX4 candidate genes differ in each group, as the paper counts them."""
    lines = []
    for design in DESIGN_DIRS:
        for group in ["G1", "G2", "G3", "G4"]:
            f = DE_DIR / design / f"de_{group}_vs_Control.csv"
            if not f.exists():
                continue
            res = pd.read_csv(f, index_col=0)
            res.index = res.index.astype(str).str.split(".").str[0]
            r = res.loc[res.index.intersection(DUX4_54)]
            sig = r["padj"] < ALPHA
            sig2 = sig & (r["log2FoldChange"].abs() >= LFC_PAPER)
            lines.append(f"[dux4-54] {design} {group}: tested {len(r)} of 54 (others removed by my filter); "
                         f"padj < {ALPHA}: {int(sig.sum())}; padj < {ALPHA} and |log2FC| >= {LFC_PAPER}: {int(sig2.sum())}")
    return lines


def paper_tables_check() -> list[str]:
    """Overlap with the authors' gene lists (Tables S5, S6, S8, S10), if they are in doc/.

    doc/paper_de_tables.csv (not committed, doc/ is ignored by git) holds the rows of the
    supplementary tables: gene_id, gene_name, table, group, log2FoldChange, padj.
    """
    f = config.ROOT / "doc" / "paper_de_tables.csv"
    if not f.exists():
        return ["[paper tables] doc/paper_de_tables.csv not found: comparison with Tables S5-S10 skipped"]
    paper = pd.read_csv(f)
    paper["gene_id"] = paper["gene_id"].astype(str).str.split(".").str[0]
    rows = []
    for group, part in paper.groupby("group"):
        p_set = set(part["gene_id"])
        p_dir = dict(zip(part["gene_id"], part["log2FoldChange"] > 0))
        for design in DESIGN_DIRS:
            res = pd.read_csv(DE_DIR / design / f"de_{group}_vs_Control.csv", index_col=0)
            res.index = res.index.astype(str).str.split(".").str[0]
            mine = res[(res["padj"] < ALPHA) & (res["log2FoldChange"].abs() >= LFC_PAPER)]
            m_set = set(mine.index)
            both = p_set & m_set
            tested = p_set & set(res.index)
            agree = np.mean([p_dir[g] == (mine.loc[g, "log2FoldChange"] > 0) for g in both]) if both else np.nan
            rows.append({"group": group, "table": part["table"].iloc[0], "design": design,
                         "paper_genes": len(p_set), "paper_genes_I_tested": len(tested),
                         "my_genes_same_threshold": len(m_set), "both": len(both),
                         "paper_only": len(p_set - m_set), "mine_only": len(m_set - p_set),
                         "share_of_paper_found": round(len(both) / len(p_set), 2),
                         "share_of_tested_paper_found": round(len(both) / len(tested), 2) if tested else np.nan,
                         "same_direction": round(float(agree), 3)})
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "paper_tables_overlap.csv", index=False)
    return ["[paper tables] my genes with padj < 0.05 and |log2FC| >= 2 against the authors' tables:",
            table.to_string(index=False)]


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
        summary += mri_checks(score.reindex(meta.index), meta)
    summary += dux4_54_check()
    summary += paper_tables_check()

    # Part B
    claims = pd.read_csv(config.ROOT / "paper" / "paper_claims.csv", dtype=str)
    claims = claims[claims["gene"].notna() & (claims["gene"].str.strip() != "")]
    if claims.empty:
        summary.append("[claims] paper/paper_claims.csv has no gene rows yet: part B skipped")
    symbol_to_id = dict(zip(gene_names["gene_name"], gene_names["gene_id_noversion"]))
    de_files = [f for d in DESIGN_DIRS for f in sorted((DE_DIR / d).glob("de_*.csv"))]
    for de_file in de_files if not claims.empty else []:
        tag = de_file.stem.removeprefix("de_")
        design = de_file.parent.name
        mine = claims[claims["my_contrast"].fillna("").str.strip().isin(["", tag])]
        if mine.empty:
            continue
        table = compare_claims(pd.read_csv(de_file, index_col=0), mine, symbol_to_id)
        table.to_csv(OUT / f"claims_vs_results_{design}_{tag}.csv", index=False)
        found = table[table["found_in_my_results"]]
        tag = f"{design} {tag}"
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