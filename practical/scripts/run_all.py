"""Run the whole practical with one command, and stop at the first silent error.

After step 1 it checks that the downloaded files are the ones I used (checksums.sha256).
After step 2 it checks that no count column was lost in the join with the sample table.
At the end it checks that the key numbers quoted in my report come out again.

Run:  uv run python scripts/run_all.py            everything, about 3 minutes after the downloads
      uv run python scripts/run_all.py --check    only the checks, on the existing results
"""

from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys

import config
import pandas as pd

SCRIPTS = config.ROOT / "scripts"
CHECKSUMS = config.ROOT / "checksums.sha256"


def check(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(f"[FAIL] {message}")
    print(f"[ok  ] {message}")


def check_files() -> None:
    """The GEO record is not checked: GEO may edit its text without changing the data."""
    for line in CHECKSUMS.read_text(encoding="utf-8").splitlines():
        expected, name = line.split()
        found = hashlib.sha256((config.RAW / name).read_bytes()).hexdigest()
        check(found == expected, f"{name} is the file used in the report (sha256)")


def check_samples() -> None:
    """Every column of the count file must still be there after the join of step 2."""
    raw = pd.read_csv(config.RAW / config.COUNTS_FILE, index_col=0, nrows=1).columns
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    kept = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0, nrows=1).columns
    lost = sorted(set(raw) - (set(kept) & set(meta.index)))
    check(not lost, f"no sample lost in the join: {len(raw) - len(lost)} of {len(raw)} kept, lost: {lost or 'none'}")
    check(meta["condition"].notna().all(), "every sample has a condition")


def check_results() -> None:
    corr = pd.read_csv(config.RESULTS / "step4_comparison" / "score_correlations.csv", index_col="variable")
    rho = corr.loc["rnaseq.score", "spearman"]
    check(abs(rho - 0.996) < 0.002, f"score agrees with the deposited score (Spearman {rho}, expected 0.996)")
    design = pd.read_csv(config.RESULTS / "step3_de" / "design_comparison.csv", index_col="contrast")
    n = design.loc["FSHD_vs_Control", "with_batch"]
    check(abs(n - 3543) <= 35, f"FSHD vs Control: {n} significant genes (expected 3543, tolerance 1 %)")


def run(script: str) -> None:
    print(f"\n=== {script}", flush=True)
    subprocess.run([sys.executable, str(SCRIPTS / script)], check=True, cwd=config.ROOT)


def main(only_check: bool) -> None:
    steps = [("step1_fetch_and_audit.py", check_files), ("step2_qc_exploration.py", check_samples),
             ("step3_differential_expression.py", None), ("step3_checks.py", None),
             ("step4_compare_with_paper.py", check_results), ("step5_reproducibility_metrics.py", None)]
    for script, test in steps:
        if not only_check:
            run(script)
        if test:
            test()
    print("\nAll checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="run the checks only")
    main(parser.parse_args().check)
