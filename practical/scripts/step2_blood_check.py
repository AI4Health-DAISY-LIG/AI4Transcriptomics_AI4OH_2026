"""Step 2 (extra check for issue #24): blood and neutrophil signal in the biopsies.

Question: is the haemoglobin signal a blood contamination tied to the recruitment site
(needle), and is the neutrophil signal blood or tissue inflammation?

Outputs (results/step2_qc/blood_check/):
  blood_by_sample.csv    haemoglobin share of the library, neutrophil score, residual, PCs
  blood_summary.txt      medians by site/condition and batch, correlations

Run:  uv run python scripts/step2_blood_check.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, spearmanr

import config

OUT = config.RESULTS / "step2_qc" / "blood_check"
HB_GENES = ["HBB", "HBA1", "HBA2"]
# Neutrophil markers (granulocyte genes that muscle cells do not express).
NEUTRO_GENES = ["S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2"]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    counts = counts[meta.index]
    names = pd.read_csv(config.GENE_NAMES)
    symbol = dict(zip(names["gene_id"], names["gene_name"]))
    symbol.update(zip(names["gene_id_noversion"], names["gene_name"]))
    sym = pd.Series([symbol.get(g, symbol.get(str(g).split(".")[0], "")) for g in counts.index],
                    index=counts.index)

    def rows(genes: list[str]) -> list[str]:
        found = [g for g in genes if (sym == g).any()]
        print(f"found {len(found)}/{len(genes)}: {found}")
        return [sym.index[sym == g][0] for g in found]

    lib = counts.sum(axis=0)
    hb_pct = counts.loc[rows(HB_GENES)].sum(axis=0) / lib * 100
    logcpm = np.log2(counts / lib * 1e6 + 1)
    neutro = logcpm.loc[rows(NEUTRO_GENES)].mean(axis=0)
    # Blood brings neutrophils with it: the part of the neutrophil score that haemoglobin
    # does not predict (residual of a straight-line fit on log2 haemoglobin) is closer to
    # neutrophils that sit in the muscle tissue.
    log_hb = np.log2(hb_pct + 1e-3)
    slope, intercept = np.polyfit(log_hb, neutro, 1)
    resid = neutro - (slope * log_hb + intercept)

    df = pd.DataFrame({"hb_pct": hb_pct, "neutro_score": neutro, "neutro_resid": resid})
    df["condition"] = meta["condition"]
    df["site"] = meta["site"] if "site" in meta else pd.Series(meta.index, index=meta.index).str[:2].map(
        {"01": "Rochester", "32": "Seattle"})
    df["batch"] = meta["char:batch"].astype(str)
    df["inflam"] = pd.to_numeric(meta["char:inflam"], errors="coerce")
    pca = config.RESULTS / "step2_qc" / "pca_scores.csv"
    if pca.exists():
        df = df.join(pd.read_csv(pca, index_col=0)[["PC1", "PC2", "PC3"]])
    df.round(4).to_csv(OUT / "blood_by_sample.csv")

    lines = []
    df["site_condition"] = df["site"] + " " + df["condition"]
    tab = df.groupby("site_condition")[["hb_pct", "neutro_score", "neutro_resid"]].agg(["count", "median"])
    lines += ["Medians by site and condition:", tab.round(3).to_string(), ""]
    roch = df[df["site"] == "Rochester"]
    p = mannwhitneyu(roch.loc[roch.condition == "FSHD", "hb_pct"], roch.loc[roch.condition == "Control", "hb_pct"]).pvalue
    lines.append(f"Haemoglobin, Rochester FSHD vs Rochester controls (same needle): Mann-Whitney p = {p:.3g}")
    fs = df[df.condition == "FSHD"]
    p = mannwhitneyu(fs.loc[fs.site == "Seattle", "hb_pct"], fs.loc[fs.site == "Rochester", "hb_pct"]).pvalue
    lines.append(f"Haemoglobin, Seattle FSHD vs Rochester FSHD (same disease): Mann-Whitney p = {p:.3g}")
    tb = df.groupby("batch")["hb_pct"].agg(["count", "median"])
    p = kruskal(*[g["hb_pct"] for _, g in df.groupby("batch")]).pvalue
    lines += ["", "Haemoglobin by batch:", tb.round(3).to_string(), f"Kruskal-Wallis p = {p:.3g}", ""]
    lines.append(f"Neutrophil score vs log2 haemoglobin, all samples: Spearman "
                 f"{spearmanr(df['neutro_score'], log_hb).statistic:.2f}")
    for col in ["neutro_score", "neutro_resid"]:
        sub = df[df["inflam"].notna()]
        r = spearmanr(sub[col], sub["inflam"])
        lines.append(f"{col} vs histological inflammation score (n={len(sub)}): "
                     f"Spearman {r.statistic:.2f}, p = {r.pvalue:.3g}")
    for pc in ["PC1", "PC2", "PC3"]:
        if pc in df:
            r = spearmanr(df["hb_pct"], df[pc])
            lines.append(f"haemoglobin vs {pc}: Spearman {r.statistic:.2f}, p = {r.pvalue:.3g}")
    top = df.sort_values("hb_pct", ascending=False)[["hb_pct", "condition", "site", "batch"]].head(5)
    lines += ["", "Five samples with the most haemoglobin:", top.round(3).to_string()]
    (OUT / "blood_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()