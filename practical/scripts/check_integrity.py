"""Verify raw-file SHA-256 checksums and strict sample-ID alignment across pipeline steps."""

import hashlib
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"
RESULTS_DIR = ROOT / "results"
COUNTS_FILE = RAW_DIR / "GSE115650_biopsy_genecounts.csv.gz"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_join(count_cols: list[str], meta_df: pd.DataFrame, key_col: str) -> int:
    meta_vals = meta_df[key_col].astype(str)
    if meta_vals.duplicated().any():
        dups = meta_vals[meta_vals.duplicated()].tolist()
        raise AssertionError(f"Duplicate IDs in sample_table['{key_col}']: {dups}")
    if len(count_cols) != len(set(count_cols)):
        raise AssertionError("Duplicate sample columns in count matrix.")
    only_counts = sorted(set(count_cols) - set(meta_vals))
    only_meta = sorted(set(meta_vals) - set(count_cols))
    if only_counts or only_meta:
        raise AssertionError(
            f"Sample join mismatch on '{key_col}': "
            f"only_in_counts={only_counts}, only_in_meta={only_meta}"
        )
    return len(count_cols)


def main() -> None:
    # 1. Create or verify SHA-256 checksums for all downloaded raw files
    manifest = RAW_DIR / "checksums.sha256"
    raw_files = sorted(
        p for p in RAW_DIR.iterdir()
        if p.is_file() and p.name not in {manifest.name, ".gitkeep"}
    )
    current = {p.name: sha256_file(p) for p in raw_files}

    if manifest.exists():
        expected = dict(
            line.strip().split("  ", 1)[::-1]
            for line in manifest.read_text(encoding="utf-8").splitlines()
            if line.strip()
        )
        assert current == expected, (
            f"Checksum mismatch!\nExpected: {expected}\nGot: {current}"
        )
        print(f"[OK] SHA-256 verified for {len(current)} raw file(s).")
    else:
        lines = [f"{digest}  {name}" for name, digest in current.items()]
        manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"[CREATED] {manifest} with {len(current)} raw file(s).")

    # 2. Enforce exact sample alignment using 'title' (never silently drop a biopsy)
    sample_table = pd.read_csv(RESULTS_DIR / "step1_audit" / "sample_table.csv")
    raw_cols = list(pd.read_csv(COUNTS_FILE, nrows=0, index_col=0).columns)
    filt_cols = list(
        pd.read_csv(PROCESSED_DIR / "counts_filtered.csv", nrows=0, index_col=0).columns
    )

    n_raw = verify_join(raw_cols, sample_table, key_col="title")
    n_filt = verify_join(filt_cols, sample_table, key_col="title")
    print(
        f"[OK] Strict join on 'title': raw={n_raw}/{len(sample_table)}, "
        f"filtered={n_filt}/{len(sample_table)}."
    )

    # 3. Demonstrate that joining on 'char:sample_id' is caught instead of failing silently
    if "char:sample_id" in sample_table.columns:
        try:
            verify_join(raw_cols, sample_table, key_col="char:sample_id")
        except AssertionError as exc:
            print(f"[EXPECTED CATCH] {exc}")


if __name__ == "__main__":
    main()