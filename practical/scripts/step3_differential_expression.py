
"""Step 3: Differential expression with PyDESeq2.

Run unadjusted models:
    uv run python scripts/step3_differential_expression.py

Run batch-adjusted models:
    uv run python scripts/step3_differential_expression.py --adjust-for-batch

Input: filtered raw integer gene counts and aligned metadata.

Outputs are separated into without_batch and with_batch
directories to preserve both statistical analyses.
"""

from __future__ import annotations

import argparse
import time

import matplotlib
import numpy as np
import pandas as pd
import pydeseq2

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import config


ALPHA = 0.05


def plots(res, sig, tag, out):

    # MA plot

    fig, ax = plt.subplots(figsize=(7, 5))

    ax.scatter(
        np.log10(res["baseMean"] + 1),
        res["log2FoldChange"],
        s=5,
        c="lightgrey",
        alpha=0.6,
    )

    ax.scatter(
        np.log10(sig["baseMean"] + 1),
        sig["log2FoldChange"],
        s=5,
        c="tab:red",
        alpha=0.7,
        label=f"padj < {ALPHA}",
    )

    ax.axhline(0, color="black", lw=0.7)

    ax.set_xlabel("log10(base mean + 1)")
    ax.set_ylabel("log2 fold change")
    ax.set_title(
        f"MA plot: {tag}\n"
        f"{len(sig)} significant genes"
    )

    ax.legend()
    fig.tight_layout()

    fig.savefig(
        out / f"ma_{tag}.png",
        dpi=200,
    )

    plt.close(fig)

    # Volcano plot
    # Clip zero p-values for visualization only.

    p = res["pvalue"].clip(
        lower=np.finfo(float).tiny
    )

    sig_p = sig["pvalue"].clip(
        lower=np.finfo(float).tiny
    )

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
        res["log2FoldChange"],
        -np.log10(p),
        s=5,
        c="lightgrey",
        alpha=0.6,
    )

    ax.scatter(
        sig["log2FoldChange"],
        -np.log10(sig_p),
        s=5,
        c="tab:red",
        alpha=0.7,
        label=f"padj < {ALPHA}",
    )

    for gene in sig.index[:10]:

        name = sig.loc[gene, "gene_name"]

        if pd.isna(name):
            name = gene

        ax.annotate(
            str(name),
            (
                sig.loc[gene, "log2FoldChange"],
                -np.log10(sig_p.loc[gene]),
            ),
            fontsize=7,
        )

    ax.axvline(0, color="black", lw=0.7)

    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(raw p-value)")
    ax.set_title(f"Volcano plot: {tag}")

    ax.legend()
    fig.tight_layout()

    fig.savefig(
        out / f"volcano_{tag}.png",
        dpi=200,
    )

    plt.close(fig)

    # Raw p-value histogram

    fig, ax = plt.subplots(figsize=(7, 5))

    ax.hist(
        res["pvalue"].dropna(),
        bins=np.linspace(0, 1, 51),
        color="steelblue",
        edgecolor="white",
    )

    ax.set_xlim(0, 1)
    ax.set_xlabel("Raw p-value")
    ax.set_ylabel("Number of genes")
    ax.set_title(f"P-value distribution: {tag}")

    fig.tight_layout()

    fig.savefig(
        out / f"pvalue_histogram_{tag}.png",
        dpi=200,
    )

    plt.close(fig)


def run_model(
    x,
    meta,
    factor,
    names,
    adjust_for_batch,
    out,
    n_cpus,
):

    design = (
        f"~ batch + {factor}"
        if adjust_for_batch
        else f"~ {factor}"
    )

    print("\n" + "=" * 65)
    print(f"FITTING MODEL: {design}")
    print("=" * 65)

    print("\nSamples per level:")
    print(meta[factor].value_counts().to_string())

    model_start = time.perf_counter()

    dds = DeseqDataSet(
        counts=x,
        metadata=meta[[factor, "batch"]].copy(),
        design=design,
        refit_cooks=True,
        n_cpus=n_cpus,
        quiet=False,
    )

    # Validate the actual PyDESeq2 design matrix.

    matrix = dds.obsm["design_matrix"]

    matrix_values = np.asarray(
        matrix,
        dtype=float,
    )

    matrix_rank = np.linalg.matrix_rank(
        matrix_values
    )

    assert matrix_values.shape[0] == len(meta)

    assert (
        matrix_rank == matrix_values.shape[1]
    ), "PyDESeq2 design matrix is rank deficient."

    print(
        f"\nActual design matrix: "
        f"{matrix_values.shape}"
    )

    print(
        f"Actual design rank: "
        f"{matrix_rank}/{matrix_values.shape[1]}"
    )

    pd.DataFrame(
        matrix_values,
        index=meta.index,
        columns=matrix.columns,
    ).to_csv(
        out / f"fitted_design_{factor}.csv",
        index_label="sample_id",
    )

    # Fit the negative binomial model.

    dds.deseq2()

    rows = []

    levels = [
        level
        for level in meta[factor].cat.categories
        if level != config.REFERENCE_LEVEL
    ]

    for level in levels:

        tag = (
            f"{level}_vs_"
            f"{config.REFERENCE_LEVEL}"
        )

        print("\n" + "-" * 65)
        print(f"TESTING CONTRAST: {tag}")
        print("-" * 65)

        stats = DeseqStats(
            dds,
            contrast=[
                factor,
                level,
                config.REFERENCE_LEVEL,
            ],
            alpha=ALPHA,
            cooks_filter=True,
            independent_filter=True,
            n_cpus=n_cpus,
            quiet=True,
        )

        stats.summary()

        res = stats.results_df.copy()

        res.insert(
            0,
            "gene_name",
            names.reindex(res.index),
        )

        res = res.sort_values(
            ["padj", "pvalue"],
            na_position="last",
        )

        # Preserve numerical precision in result files.

        res.to_csv(
            out / f"de_{tag}.csv",
            index_label="gene_id",
        )

        sig = res[
            res["padj"].notna()
            & (res["padj"] < ALPHA)
        ].copy()

        n_up = int(
            (sig["log2FoldChange"] > 0).sum()
        )

        n_down = int(
            (sig["log2FoldChange"] < 0).sum()
        )

        n_zero = int(
            (sig["log2FoldChange"] == 0).sum()
        )

        n_other = len(sig) - n_up - n_down - n_zero

        row = {
            "comparison": tag,
            "design": design,
            "model_samples": len(meta),
            "contrast_case_samples": int(
                meta[factor].eq(level).sum()
            ),
            "contrast_control_samples": int(
                meta[factor].eq(
                    config.REFERENCE_LEVEL
                ).sum()
            ),
            "genes_input": len(res),
            "genes_with_pvalue": int(
                res["pvalue"].notna().sum()
            ),
            "genes_with_padj": int(
                res["padj"].notna().sum()
            ),
            "genes_without_pvalue": int(
                res["pvalue"].isna().sum()
            ),
            "genes_without_padj": int(
                res["padj"].isna().sum()
            ),
            "significant": len(sig),
            "upregulated": n_up,
            "downregulated": n_down,
            "significant_zero_lfc": n_zero,
            "significant_other_lfc": n_other,
        }

        rows.append(row)

        print(f"Genes in results: {len(res)}")
        print(
            "Genes with raw p-value: "
            f"{row['genes_with_pvalue']}"
        )
        print(
            "Genes with adjusted p-value: "
            f"{row['genes_with_padj']}"
        )
        print(f"Significant genes: {len(sig)}")
        print(f"Upregulated: {n_up}")
        print(f"Downregulated: {n_down}")
        print(f"Significant with zero LFC: {n_zero}")
        print(f"Significant with other LFC: {n_other}")

        # Save significant genes and top 10 genes.

        sig.to_csv(
            out / f"significant_{tag}.csv",
            index_label="gene_id",
        )

        res[res["padj"].notna()].head(10).to_csv(
            out / f"top10_{tag}.csv",
            index_label="gene_id",
        )

        plots(res, sig, tag, out)

    elapsed = time.perf_counter() - model_start

    print(
        f"\nModel completed in "
        f"{elapsed / 60:.2f} minutes."
    )

    return rows


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--adjust-for-batch",
        action="store_true",
        help="Include sequencing batch in the design.",
    )

    parser.add_argument(
        "--n-cpus",
        type=int,
        default=2,
        help="Number of CPU workers.",
    )

    args = parser.parse_args()

    start = time.perf_counter()

    mode = (
        "with_batch"
        if args.adjust_for_batch
        else "without_batch"
    )

    out = config.RESULTS / "step3_de" / mode
    out.mkdir(parents=True, exist_ok=True)

    print("=" * 65)
    print("STEP 3: DIFFERENTIAL EXPRESSION")
    print("=" * 65)

    print(f"Analysis mode: {mode}")
    print(f"PyDESeq2 version: {pydeseq2.__version__}")
    print(f"Significance threshold: {ALPHA}")
    print(f"CPU workers: {args.n_cpus}")

    # 1. Load and validate raw integer counts.

    counts = pd.read_csv(
        config.PROCESSED / "counts_filtered.csv",
        index_col=0,
    )

    assert counts.shape == (19258, 43)
    assert counts.index.is_unique
    assert counts.columns.is_unique

    values = counts.to_numpy(dtype=float)

    assert np.isfinite(values).all()
    assert (values >= 0).all()
    assert (values == np.floor(values)).all()

    # No rounding or normalization before PyDESeq2.

    x = counts.T.astype("int64")

    # 2. Load and align sample metadata.

    meta = pd.read_csv(
        config.PROCESSED / "metadata.csv",
        index_col=0,
    )

    assert meta.index.is_unique
    assert set(meta.index) == set(x.index)

    meta = meta.loc[x.index].copy()

    assert meta.index.equals(x.index)

    meta["condition"] = pd.Categorical(
        meta["condition"],
        categories=["Control", "FSHD"],
    )

    meta["batch"] = pd.Categorical(
        meta["char:batch"],
        categories=["I", "II", "III", "IV"],
    )

    assert meta["condition"].notna().all()
    assert meta["batch"].notna().all()

    rank = pd.to_numeric(
        meta[config.GROUP_COL],
        errors="coerce",
    )

    fshd_mask = meta["condition"].eq("FSHD")

    assert rank[fshd_mask].isin(
        [1, 2, 3, 4]
    ).all()

    group = (
        "G" + rank.astype("Int64").astype(str)
    ).where(rank.notna())

    group.loc[
        meta["condition"].eq("Control")
    ] = "Control"

    meta["group"] = pd.Categorical(
        group,
        categories=[
            "Control", "G1", "G2", "G3", "G4"
        ],
    )

    assert meta["group"].notna().all()

    assert meta["condition"].value_counts().to_dict() == {
        "FSHD": 34,
        "Control": 9,
    }

    assert meta["group"].value_counts().to_dict() == {
        "Control": 9,
        "G1": 10,
        "G2": 5,
        "G3": 13,
        "G4": 6,
    }

    # 3. Load GENCODE v24 gene annotations.

    names = pd.read_csv(
        config.GENE_NAMES,
        index_col="gene_id",
    )["gene_name"]

    assert names.index.is_unique

    print(f"\nInput samples: {x.shape[0]}")
    print(f"Input genes: {x.shape[1]}")

    print(
        "Genes with annotation: "
        f"{names.reindex(x.columns).notna().sum()}"
    )

    # 4. Fit overall disease model.

    rows = run_model(
        x=x,
        meta=meta,
        factor="condition",
        names=names,
        adjust_for_batch=args.adjust_for_batch,
        out=out,
        n_cpus=args.n_cpus,
    )

    # 5. Fit RNA-seq group model.

    rows += run_model(
        x=x,
        meta=meta,
        factor="group",
        names=names,
        adjust_for_batch=args.adjust_for_batch,
        out=out,
        n_cpus=args.n_cpus,
    )

    # 6. Save combined differential expression summary.

    summary = pd.DataFrame(rows)

    summary.to_csv(
        out / "de_summary.csv",
        index=False,
    )

    display_columns = [
        "comparison",
        "genes_input",
        "genes_with_pvalue",
        "genes_with_padj",
        "significant",
        "upregulated",
        "downregulated",
    ]

    summary_text = summary[
        display_columns
    ].to_string(index=False)

    elapsed = time.perf_counter() - start

    report = [
        "STEP 3: DIFFERENTIAL EXPRESSION SUMMARY",
        "=" * 65,
        f"Analysis mode: {mode}",
        f"PyDESeq2 version: {pydeseq2.__version__}",
        f"Samples: {x.shape[0]}",
        f"Filtered raw count genes: {x.shape[1]}",
        f"Reference category: {config.REFERENCE_LEVEL}",
        f"Adjusted p-value threshold: {ALPHA}",
        "Additional fold-change threshold: None",
        "Cook's distance filtering: Enabled",
        "Independent filtering: Enabled",
        "Log2 fold-change shrinkage: Not applied",
        "",
        "MODEL FORMULAS",
        summary["design"].drop_duplicates().to_string(
            index=False
        ),
        "",
        "DIFFERENTIAL EXPRESSION RESULTS",
        summary_text,
        "",
        "Genes with pvalue: non-missing raw p-values.",
        "Genes with padj: non-missing adjusted p-values.",
        "Significant: padj < 0.05.",
        "Upregulated: significant with positive log2FC.",
        "Downregulated: significant with negative log2FC.",
        "",
        f"Total runtime: {elapsed / 60:.2f} minutes",
        f"Output directory: {out}",
        "",
        "ANALYSIS COMPLETED SUCCESSFULLY",
    ]

    (out / "summary.txt").write_text(
        "\n".join(report) + "\n",
        encoding="utf-8",
    )

    print("\n" + "=" * 65)
    print("\n".join(report))
    print("=" * 65)


if __name__ == "__main__":
    main()
