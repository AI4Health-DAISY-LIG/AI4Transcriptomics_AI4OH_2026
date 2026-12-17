"""End-to-end pipeline runner and reproducibility verifier for GSE115650.

Coded reproducibility measure (Part 2 of the practical):
  1. Executes Steps 1 -> 2 -> 3 -> 4 in one command (or verifies existing outputs
     with `--verify-only`).
  2. Verifies SHA-256 checksums of the three raw external inputs (GEO SOFT record,
     GEO raw counts, GENCODE v24 GTF) to detect silent upstream file drift.
  3. Runs automated integrity assertions:
     - 43/43 samples retained and identically ordered across counts and metadata
       (guarding against the GSM3186680 / 01-0022-1 sample_id mismatch bug);
     - all 4 DUX4 biomarkers present after Step 2 gene filtering;
     - all expected Step 1-4 outputs exist and are non-empty;
     - biomarker score Spearman correlation with deposited GEO score >= 0.99.
  4. Writes a machine-readable provenance manifest to
     `results/reproducibility_manifest.json` recording environment versions,
     input/output SHA-256 hashes, and check outcomes.

Run:
  uv run python scripts/run_all.py                # full pipeline + verification
  uv run python scripts/run_all.py --verify-only  # verify inputs and outputs only
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

import config

EXPECTED_RAW_SHA256 = {
    f"{config.ACC}_all.soft.txt": "ce952c984745a82895aad3261ad1b008e933858c530df65d4c17b3b83740380b",
    config.COUNTS_FILE: "9e26abec8fe55c78013e6ae2e6627fc9324da4b564545489baad4e64461cc08f",
    config.ANNOTATION_FILE: "147e62909c2cdd622433edae71796367b5774aa17f676174242801a79220093d",
}

PIPELINE_STEPS = [
    "step1_fetch_and_audit.py",
    "step2_qc_exploration.py",
    "step3_differential_expression.py",
    "step4_compare_with_paper.py",
]

KEY_OUTPUTS = [
    "step1_audit/sample_table.csv",
    "step1_audit/counts_header_check.txt",
    "step1_audit/crosstab_batch.csv",
    "step1_audit/missing_values.csv",
    "step2_qc/gene_filter.txt",
    "step2_qc/pca_scores.csv",
    "step2_qc/pca_variance.csv",
    "step2_qc/pca_ntop_sensitivity.csv",
    "step3_de/summary.txt",
    "step3_de/design_comparison.csv",
    "step3_de/de_FSHD_vs_Control.csv",
    "step3_de/de_G1_vs_Control.csv",
    "step3_de/de_G2_vs_Control.csv",
    "step3_de/de_G3_vs_Control.csv",
    "step3_de/de_G4_vs_Control.csv",
    "step4_comparison/summary.txt",
    "step4_comparison/biomarker_score.csv",
    "step4_comparison/score_correlations.csv",
    "step4_comparison/claims_vs_results_FSHD_vs_Control.csv",
    "step4_comparison/claims_vs_results_G3_vs_Control.csv",
    "step4_comparison/claims_vs_results_G4_vs_Control.csv",
]

TRACKED_PACKAGES = [
    "pydeseq2",
    "pandas",
    "numpy",
    "scipy",
    "scikit-learn",
    "matplotlib",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_pipeline() -> None:
    scripts_dir = Path(__file__).resolve().parent
    for script in PIPELINE_STEPS:
        print(f"=== Running {script} ===")
        subprocess.run([sys.executable, str(scripts_dir / script)], check=True)


def verify() -> dict:
    checks: dict[str, bool] = {}

    # 1. Verify raw input checksums.
    raw_records: dict[str, dict] = {}
    all_raw_ok = True
    for fname, expected in EXPECTED_RAW_SHA256.items():
        p = config.RAW / fname
        exists = p.exists()
        actual = sha256_file(p) if exists else None
        matched = exists and (actual == expected)
        all_raw_ok = all_raw_ok and matched
        raw_records[fname] = {
            "exists": exists,
            "bytes": p.stat().st_size if exists else 0,
            "sha256": actual,
            "expected_sha256": expected,
            "matches_expected": matched,
        }
    checks["raw_inputs_sha256_verified"] = all_raw_ok

    # 2. Verify sample join & alignment integrity (43/43 samples, no silent drop).
    counts = pd.read_csv(config.PROCESSED / "counts_filtered.csv", index_col=0)
    meta = pd.read_csv(config.PROCESSED / "metadata.csv", index_col=0)
    checks["all_43_samples_retained"] = (counts.shape[1] == 43) and (len(meta) == 43)
    checks["counts_metadata_exact_order_match"] = list(counts.columns) == list(meta.index)
    checks["gsm3186680_rescued"] = "01-0022-1" in counts.columns

    # 3. Verify all 4 DUX4 biomarkers survive Step 2 gene filtering.
    gn = pd.read_csv(config.GENE_NAMES)
    s2i = dict(zip(gn["gene_name"], gn["gene_id_noversion"]))
    kept_noversion = set(counts.index.astype(str).str.split(".").str[0])
    checks["all_4_biomarkers_retained"] = all(s2i[b] in kept_noversion for b in config.BIOMARKERS)

    # 4. Verify key result outputs exist and record their SHA-256 hashes.
    output_hashes: dict[str, str] = {}
    outputs_ok = True
    for rel in KEY_OUTPUTS:
        p = config.RESULTS / rel
        if p.exists() and p.stat().st_size > 0:
            output_hashes[rel] = sha256_file(p)
        else:
            outputs_ok = False
            output_hashes[rel] = "MISSING"
    checks["all_key_outputs_present"] = outputs_ok

    # 5. Verify biomarker score reproduces deposited score ranking (Spearman >= 0.99).
    corr = pd.read_csv(config.RESULTS / "step4_comparison" / "score_correlations.csv")
    r_dep = float(corr.loc[corr["variable"] == "rnaseq.score", "spearman"].iloc[0])
    checks["biomarker_score_spearman_ge_0_99"] = r_dep >= 0.99

    pkg_versions = {}
    for pkg in TRACKED_PACKAGES:
        try:
            pkg_versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pkg_versions[pkg] = "not-installed"

    manifest = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": pkg_versions,
        "raw_inputs": raw_records,
        "checks": checks,
        "all_checks_passed": all(checks.values()),
        "key_output_sha256": output_hashes,
    }
    out_path = config.RESULTS / "reproducibility_manifest.json"
    out_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Run and verify the GSE115650 pipeline.")
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Skip running Steps 1-4 and only verify raw checksums, invariants, and outputs.",
    )
    args = parser.parse_args()
    if not args.verify_only:
        run_pipeline()
    manifest = verify()
    for name, ok in manifest["checks"].items():
        print(f"[{'PASS' if ok else 'FAIL'}] {name}")
    if not manifest["all_checks_passed"]:
        raise SystemExit("Reproducibility verification failed; see results/reproducibility_manifest.json")
    print("All reproducibility checks passed -> results/reproducibility_manifest.json")


if __name__ == "__main__":
    main()
