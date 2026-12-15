"""Compare the saved logCPM biomarker score with a VST-based score."""

import pandas as pd
from pydeseq2.dds import DeseqDataSet

import config


def calculate_vst_score(counts, metadata, gene_names, controls):
    expressed = counts.loc[(counts != 0).any(axis=1)]
    candidates = gene_names.loc[gene_names["gene_id"].isin(expressed.index)]
    marker_ids = []
    for symbol in config.BIOMARKERS:
        ids = candidates.loc[candidates["gene_name"].eq(symbol), "gene_id"].unique()
        if len(ids) != 1:
            raise ValueError(f"Expected one count-matrix ID for {symbol}, found {len(ids)}.")
        marker_ids.append(ids[0])

    dataset = DeseqDataSet(counts=expressed.T, metadata=metadata[["condition"]],
                          design="~1", n_cpus=1, quiet=True)
    dataset.vst(use_design=False)
    transformed = pd.DataFrame(dataset.layers["vst_counts"], index=dataset.obs_names,
                               columns=dataset.var_names)
    markers = transformed.loc[metadata.index, marker_ids]
    return markers.sub(markers.loc[controls].mean()).sum(axis=1, min_count=len(marker_ids))


def main():
    baseline = pd.read_csv(config.RESULTS / "step4_comparison" / "biomarker_score.csv", index_col=0)
    metadata = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    if not baseline.index.is_unique or not metadata.index.is_unique:
        raise ValueError("Sample IDs must be unique in the baseline and metadata.")
    if set(baseline.index) != set(metadata.index):
        raise ValueError("The saved Step 4 scores must cover the same samples as the metadata.")
    metadata = metadata.loc[baseline.index]
    controls = metadata["condition"].eq(config.REFERENCE_LEVEL)
    group = pd.to_numeric(baseline["deposited_group"], errors="coerce").where(~controls, 0)
    if not controls.any() or not group.isin([0, 1, 2, 3, 4]).all() or group[~controls].eq(0).any():
        raise ValueError("Expected controls and deposited FSHD group labels from 1 to 4.")

    counts = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0).loc[:, baseline.index]
    names = pd.read_csv(config.GENE_NAMES)
    scores = pd.DataFrame({"condition": metadata["condition"], "group": group.astype(int),
                           "logCPM": pd.to_numeric(baseline["my_score"]),
                           "VST": calculate_vst_score(counts, metadata, names, controls)})
    if scores[["logCPM", "VST"]].isna().any().any():
        raise ValueError("Both scoring methods must return a score for every sample.")

    variables = {"GEO score": baseline["deposited_score"], "STIR": metadata["char:stir"],
                 "Pathology": metadata["char:path.score"]}
    lines = [f"Samples: {len(scores)} ({controls.sum()} controls)", "", "Spearman correlations"]
    for name, values in variables.items():
        values = pd.to_numeric(values, errors="coerce")
        matched = ~controls & values.notna()
        correlations = [scores.loc[matched, method].corr(values[matched], method="spearman")
                        for method in ("logCPM", "VST")]
        lines.append(f"{name} (n={matched.sum()}): logCPM={correlations[0]:.6f}, VST={correlations[1]:.6f}")

    for method in ("logCPM", "VST"):
        by_group = scores.groupby("group")[method]
        g1, g2 = by_group.get_group(1), by_group.get_group(2)
        nonordered_pairs = sum(a >= b for a in g1 for b in g2)
        lines.extend(["", method, by_group.agg(["count", "min", "median", "max"]).to_string(),
                      f"G2 minimum minus G1 maximum: {g2.min() - g1.max():.6f}",
                      f"G1 score >= G2 score: {nonordered_pairs}/{len(g1) * len(g2)} pairs"])

    output = config.RESULTS / "step4_sensitivity"
    output.mkdir(parents=True, exist_ok=True)
    scores.to_csv(output / "scores_by_sample.csv", index_label="sample")
    summary = "\n".join(lines) + "\n"
    (output / "summary.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()
