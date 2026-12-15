#!/usr/bin/env bash
# Rerun the whole practical, from the GEO download to the comparison with the paper,
# in the order the steps depend on each other. Stops at the first error (set -e), so a
# step that fails (for example a sample lost in the join of step 2) cannot go unnoticed.
#
# Usage, from the practical/ folder:   bash run_all.sh
# Afterwards, `git status` lists every committed result that the rerun changed.
set -euo pipefail
cd "$(dirname "$0")"

uv sync --frozen            # the exact package versions of uv.lock

for step in step1_fetch_and_audit step2_qc_exploration step3_differential_expression \
            step4_compare_with_paper step2_blood_check; do
  echo "===== ${step} ====="
  uv run python "scripts/${step}.py"
done

echo "===== done: all steps ran. Run 'git status' to see which results changed. ====="