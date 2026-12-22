#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# File:    checks/run_checks.sh
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471.
# Purpose: Build every table and figure with the default settings of its
#          script, compare each with the paper by code, and write the
#          comparison as Markdown.
# Usage:   bash checks/run_checks.sh [RESULTS.md]
#          Run from the repository root. Outputs go to results/ and figures/
#          (or under ZINULL_OUTPUT). The comparison is written to the file
#          given, checks/RESULTS.md by default. Exit status 1 if a check fails.
# -----------------------------------------------------------------------------
set -euo pipefail
python=${PYTHON:-python3}  # a Python 3 interpreter (standard library only)
output=${ZINULL_OUTPUT:-$(pwd)}
report=${1:-checks/RESULTS.md}
data=${ZINULL_DATA:-data/realdata.txt}
# The published figure files are not in the repository (they belong to the
# journal). Put them in archive/figures/, or name their folder in
# ZINULL_FIGURES, to compare the figures with them.
published=${ZINULL_FIGURES:-archive/figures}

for script in scripts/*.R; do
  # Outputs of the protein domain data are skipped when data/realdata.txt,
  # which is not included in the repository, is not there.
  if [ ! -f "$data" ] && grep -q 'data/realdata.txt' "$script"; then
    echo "skipped $script ($data not found)"
    continue
  fi
  Rscript "$script" > /dev/null
done

status=0
"$python" checks/check_tables.py "$output/results" "$output/results/checks" || status=1
if [ -d "$published" ]; then
  "$python" checks/check_figures.py "$published" "$output/figures" "$output/results/checks" || status=1
else
  echo "skipped the figure comparison ($published not found)"
fi
"$python" checks/write_results.py "$output/results/checks" > "$report"
exit $status
