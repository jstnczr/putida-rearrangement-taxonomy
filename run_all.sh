#!/usr/bin/env bash
# Run the whole analysis in order. Requires: data/lists/alloputida_gtdb.csv and mixed_gtdb.csv
set -euo pipefail
source "$(dirname "$0")/scripts/config.sh"
cd "$REPO"

python scripts/01_lists.py
bash   scripts/02_download.sh
python scripts/03_dedup_pools.py
python scripts/04_controls.py
bash   scripts/05_align.sh          # slowest step (about 1 h on 4 cores). Safe to stop and rerun.
python scripts/06_call_pairs.py     # stops here if any control fails
python scripts/07_score.py
Rscript scripts/08_figures.R
