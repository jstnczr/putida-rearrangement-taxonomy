#!/usr/bin/env bash
# Step 14 (sensitivity check): rerun the analysis on ALL de-duplicated genomes
# (79 mixed, 50 P. alloputida) instead of pools of 30.
# About 2,900 new alignments; roughly 1 to 1.5 hours. Safe to stop and restart:
# finished pairs are skipped. Run from the repo folder:  bash scripts/14_full_sets.sh
set -euo pipefail
source "$(dirname "$0")/config.sh"

python3 "$REPO/scripts/14_full_sets.py" prepare

tail -n +2 "$REPO/data/lists/align_todo.tsv" | parallel -j "$CORES" --colsep '\t' --bar \
  bash "$REPO/scripts/align_pair.sh" {1} {2} {3} {4} {5}

python3 "$REPO/scripts/14_full_sets.py" score
echo "Done. Results: results/full_sets_summary.txt"
