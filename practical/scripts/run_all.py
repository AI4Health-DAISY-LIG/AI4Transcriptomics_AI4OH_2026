"""Re-run the whole practical with one command; keep each design in its own folder.

Run:  uv run python scripts/run_all.py --design both
      uv run python scripts/run_all.py --design with_batch
"""
import argparse
import datetime
import os
import shutil
import subprocess
import sys

import config

SCRIPTS = config.ROOT / "scripts"
# Order matters: the design listed last stays in results/step3_de and results/step4_comparison.
DESIGNS = {"without_batch": "0", "with_batch": "1"}


def run(script, env=None):
    print(f"\n=== {script} ===", flush=True)
    subprocess.run([sys.executable, str(SCRIPTS / script)], cwd=config.ROOT, env=env, check=True)


def commit_hash():
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=config.ROOT,
                             capture_output=True, text=True, check=True)
        return out.stdout.strip()
    except Exception:
        return "unknown"


def main(design):
    names = list(DESIGNS) if design == "both" else [design]
    run("step1_fetch_and_audit.py")
    run("step2_qc_exploration.py")
    for name in names:
        env = {**os.environ, "ADJUST_FOR_BATCH": DESIGNS[name]}
        run("step3_differential_expression.py", env)
        run("step4_compare_with_paper.py", env)
        dest = config.RESULTS / "runs" / name
        shutil.rmtree(dest, ignore_errors=True)
        for folder in ("step3_de", "step4_comparison"):
            shutil.copytree(config.RESULTS / folder, dest / folder)
        (dest / "run_info.txt").write_text(
            f"design: {name}\ndate: {datetime.datetime.now():%Y-%m-%d %H:%M}\n"
            f"commit: {commit_hash()}\n", encoding="utf-8")
        print(f"saved in {dest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", choices=["with_batch", "without_batch", "both"], default="both")
    main(parser.parse_args().design)