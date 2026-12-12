
"""Step 3.3: Validate differential expression input data.

Check filtered raw counts, metadata alignment, sample labels,
filtering criteria and DUX4 biomarker retention before PyDESeq2.
"""

from pathlib import Path

import numpy as np
import pandas as pd

import config


OUT = config.RESULTS / "step3_de" / "input_validation"
OUT.mkdir(parents=True, exist_ok=True)

COUNTS_FILE = config.PROCESSED / "counts_filtered.csv"
METADATA_FILE = config.PROCESSED / "metadata.csv"
GENE_NAMES_FILE = config.GENE_NAMES

EXPECTED_GENES = 19258
EXPECTED_SAMPLES = 43
EXPECTED_FSHD = 34
EXPECTED_CONTROLS = 9

MIN_COUNT = 10
MIN_SAMPLES = 9

lines = []
checks = []


def report(message=""):
    """Print and retain a report line."""
    message = str(message)
    print(message)
    lines.append(message)


def check(name, observed, expected, passed):
    """Record a validation check."""
    status = "PASS" if passed else "FAIL"

    checks.append({
        "check": name,
        "observed": observed,
        "expected": expected,
        "status": status,
    })

    report(
        f"[{status}] {name}: {observed} "
        f"(expected: {expected})"
    )


report("=" * 65)
report("STEP 3.3: DIFFERENTIAL EXPRESSION INPUT VALIDATION")
report("=" * 65)

# 1. Load input files
report("\n1. INPUT FILES")

counts = pd.read_csv(COUNTS_FILE, index_col=0)
meta = pd.read_csv(METADATA_FILE, index_col=0)
names = pd.read_csv(GENE_NAMES_FILE, index_col="gene_id")

report(f"Counts: {COUNTS_FILE.relative_to(config.ROOT)}")
report(f"Metadata: {METADATA_FILE.relative_to(config.ROOT)}")
report(f"Gene names: {GENE_NAMES_FILE.relative_to(config.ROOT)}")

# 2. Matrix dimensions
report("\n2. MATRIX DIMENSIONS")

n_genes, n_samples = counts.shape

check(
    "Number of genes",
    n_genes,
    EXPECTED_GENES,
    n_genes == EXPECTED_GENES,
)

check(
    "Number of count samples",
    n_samples,
    EXPECTED_SAMPLES,
    n_samples == EXPECTED_SAMPLES,
)

check(
    "Number of metadata samples",
    len(meta),
    EXPECTED_SAMPLES,
    len(meta) == EXPECTED_SAMPLES,
)

# 3. Identifier uniqueness
report("\n3. IDENTIFIER UNIQUENESS")

duplicate_genes = int(counts.index.duplicated().sum())
duplicate_samples = int(counts.columns.duplicated().sum())
duplicate_meta = int(meta.index.duplicated().sum())

check("Duplicate gene IDs", duplicate_genes, 0,
      duplicate_genes == 0)

check("Duplicate count sample IDs", duplicate_samples, 0,
      duplicate_samples == 0)

check("Duplicate metadata sample IDs", duplicate_meta, 0,
      duplicate_meta == 0)

# 4. Count integrity
report("\n4. RAW COUNT INTEGRITY")

numeric_counts = counts.apply(pd.to_numeric, errors="coerce")
values = numeric_counts.to_numpy(dtype=float)

missing = int(np.isnan(values).sum())
infinite = int(np.isinf(values).sum())
negative = int((values < 0).sum())

finite_values = values[np.isfinite(values)]
fractional = int(
    (finite_values != np.floor(finite_values)).sum()
)

check("Missing or non-numeric counts", missing, 0,
      missing == 0)

check("Infinite counts", infinite, 0,
      infinite == 0)

check("Negative counts", negative, 0,
      negative == 0)

check("Fractional counts", fractional, 0,
      fractional == 0)

if finite_values.size:
    report(f"Minimum count: {finite_values.min():.0f}")
    report(f"Maximum count: {finite_values.max():.0f}")

all_zero = int((numeric_counts == 0).all(axis=1).sum())

check("All-zero genes", all_zero, 0,
      all_zero == 0)

# 5. Confirm Step 2 filtering
report("\n5. FILTERING CRITERION")

passing_filter = (
    (numeric_counts >= MIN_COUNT).sum(axis=1)
    >= MIN_SAMPLES
)

failing_filter = int((~passing_filter).sum())

report(
    f"Required filter: >= {MIN_COUNT} counts "
    f"in >= {MIN_SAMPLES} samples"
)

check(
    "Genes failing selected filter",
    failing_filter,
    0,
    failing_filter == 0,
)

# 6. Sample alignment
report("\n6. SAMPLE ALIGNMENT")

counts_only = sorted(set(counts.columns) - set(meta.index))
metadata_only = sorted(set(meta.index) - set(counts.columns))

check("Samples found only in counts",
      len(counts_only), 0, not counts_only)

check("Samples found only in metadata",
      len(metadata_only), 0, not metadata_only)

report(f"Count-only sample IDs: {counts_only}")
report(f"Metadata-only sample IDs: {metadata_only}")

same_order = counts.columns.equals(meta.index)
report(f"Identical original sample order: {same_order}")

if (
    not counts_only
    and not metadata_only
    and duplicate_samples == 0
    and duplicate_meta == 0
):
    aligned_meta = meta.loc[counts.columns]

    aligned = counts.columns.equals(aligned_meta.index)

    check("Sample alignment after reordering",
          aligned, True, aligned)
else:
    check("Sample alignment after reordering",
          False, True, False)

# 7. Condition and batch
report("\n7. CONDITION AND BATCH")

required_columns = [
    "condition",
    "char:batch",
    config.GROUP_COL,
]

missing_columns = [
    col for col in required_columns
    if col not in meta.columns
]

check("Missing required metadata columns",
      len(missing_columns), 0, not missing_columns)

if missing_columns:
    report(f"Missing columns: {missing_columns}")

if "condition" in meta.columns:
    condition = meta["condition"].astype("string").str.strip()

    missing_condition = int(
        (condition.isna() | condition.eq("")).sum()
    )

    invalid_condition = int(
        (~condition.isin(["FSHD", "Control"])).sum()
    )

    n_fshd = int(condition.eq("FSHD").sum())
    n_control = int(condition.eq("Control").sum())

    check("Missing condition values",
          missing_condition, 0, missing_condition == 0)

    check("Invalid condition labels",
          invalid_condition, 0, invalid_condition == 0)

    check("FSHD samples", n_fshd,
          EXPECTED_FSHD, n_fshd == EXPECTED_FSHD)

    check("Control samples", n_control,
          EXPECTED_CONTROLS, n_control == EXPECTED_CONTROLS)

    report("\nCondition distribution:")
    report(condition.value_counts(dropna=False).to_string())

if "char:batch" in meta.columns:
    batch = meta["char:batch"].astype("string").str.strip()

    missing_batch = int(
        (batch.isna() | batch.eq("")).sum()
    )

    check("Missing batch values",
          missing_batch, 0, missing_batch == 0)

    report("\nBatch distribution:")
    report(batch.value_counts(dropna=False).to_string())

# 8. RNA-seq ranks
report("\n8. AUTHORS' RNA-SEQ RANKS")

if (
    config.GROUP_COL in meta.columns
    and "condition" in meta.columns
):
    rank = pd.to_numeric(
        meta[config.GROUP_COL], errors="coerce"
    )

    fshd_rank = rank[condition.eq("FSHD").fillna(False)]

    missing_rank = int(fshd_rank.isna().sum())

    invalid_rank = int(
        (
            fshd_rank.notna()
            & ~fshd_rank.isin([1, 2, 3, 4])
        ).sum()
    )

    report(f"FSHD samples with missing rank: {missing_rank}")

    check("Invalid non-missing FSHD ranks",
          invalid_rank, 0, invalid_rank == 0)

    report("\nFSHD RNA-seq rank distribution:")
    report(fshd_rank.value_counts(dropna=False)
           .sort_index().to_string())

# 9. DUX4 biomarkers
report("\n9. DUX4 BIOMARKER RETENTION")

biomarker_rows = []

for symbol in config.BIOMARKERS:
    gene_ids = names.index[
        names["gene_name"].eq(symbol)
    ].tolist()

    retained_ids = [
        gene_id for gene_id in gene_ids
        if gene_id in counts.index
    ]

    retained = bool(retained_ids)

    check(
        f"Biomarker {symbol} retained",
        retained,
        True,
        retained,
    )

    biomarker_rows.append({
        "gene_name": symbol,
        "annotated_gene_ids": ";".join(map(str, gene_ids)),
        "retained_gene_ids": ";".join(map(str, retained_ids)),
        "retained": retained,
    })

pd.DataFrame(biomarker_rows).to_csv(
    OUT / "biomarker_validation.csv",
    index=False,
)

# 10. PyDESeq2 orientation
report("\n10. PYDESEQ2 INPUT ORIENTATION")

report(f"Original matrix: {counts.shape}")
report(f"Transposed matrix: {counts.T.shape}")

check(
    "PyDESeq2 input dimensions",
    str(counts.T.shape),
    str((EXPECTED_SAMPLES, EXPECTED_GENES)),
    counts.T.shape == (EXPECTED_SAMPLES, EXPECTED_GENES),
)

# 11. Final validation summary
report("\n11. FINAL VALIDATION SUMMARY")

validation = pd.DataFrame(checks)

n_pass = int(validation["status"].eq("PASS").sum())
n_fail = int(validation["status"].eq("FAIL").sum())

report(f"Total validation checks: {len(validation)}")
report(f"Passed checks: {n_pass}")
report(f"Failed checks: {n_fail}")

if n_fail == 0:
    report("OVERALL STATUS: PASS")
    report("Input validation checks passed.")
else:
    report("OVERALL STATUS: FAIL")
    report("Investigate failed checks before fitting models.")

validation.to_csv(
    OUT / "input_validation_checks.csv",
    index=False,
)

report("\nValidation reports saved in:")
report(str(OUT))

(OUT / "input_validation_report.txt").write_text(
    "\n".join(lines) + "\n",
    encoding="utf-8",
)

if n_fail:
    raise SystemExit(1)
