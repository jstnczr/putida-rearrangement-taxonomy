#!/usr/bin/env bash
# Run the whole analysis in order. Requires: data/lists/alloputida_gtdb.csv and mixed_gtdb.csv
set -euo pipefail
source "$(dirname "$0")/scripts/config.sh"
cd "$REPO"

python scripts/01_lists.py
bash   scripts/02_download.sh
python scripts/03_dedup_pools.py
python scripts/04_controls.py
bash   scripts/05_align.sh          # slowest step (about 20 min on 8 cores). Safe to stop and rerun.
python scripts/06_call_pairs.py     # stops here if any control fails
python scripts/07_score.py
python scripts/12_extra_analyses.py # dose-response and coverage cutoff sweep
Rscript scripts/08_figures.R        # figures 3, 4 (a, b), 6 (a, b, c), S1
Rscript scripts/09_genoform_figure.R # figure 5
Rscript scripts/10_dotplots.R       # figure 7, reads alignments in $WORK/coords
Rscript scripts/11_qc_figure.R      # figure S2
Rscript scripts/13_extra_figures.R   # controls and dose-response figures
