"""Check that no sample is lost between the raw count file and the files of step 2.

Fails with an error if a column of the raw counts is missing from the metadata or from
the filtered counts, or if a sample has no condition.

Run after step 2:  uv run python scripts/check_samples.py
"""

import sys

import pandas as pd

import config


def main() -> None:
    raw = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0, nrows=0).columns
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    filtered = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0, nrows=0).columns

    problems = []
    for name, kept in [("metadata.csv", meta.index), ("counts_filtered.csv", filtered)]:
        lost = [s for s in raw if s not in kept]
        if lost:
            problems.append(f"{len(lost)} sample(s) missing from {name}: {lost}")
    if meta["condition"].isna().any():
        problems.append(f"samples without condition: {list(meta.index[meta['condition'].isna()])}")

    if problems:
        sys.exit("SAMPLE CHECK FAILED\n" + "\n".join(problems))
    print(f"SAMPLE CHECK OK: all {len(raw)} samples of the raw counts are kept")


if __name__ == "__main__":
    main()
