#!/usr/bin/env bash
# run_extension.sh
#
# Three-group heatmap extension: NCBI "P. putida" label vs GTDB P. alloputida
# vs GTDB P. putida sensu stricto.
#
# Edit the two species names below after script 15 tells you what they are,
# then run this. Every step is resumable, so re-running is cheap.
#
#   bash run_extension.sh
#
set -euo pipefail

# Needs the project environment, not conda base:
#   conda activate putida-rasr
# Runs from either the repo root or scripts/.
_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for _c in "$_here/scripts/config.sh" "$_here/config.sh"; do
  [[ -f "$_c" ]] && { source "$_c"; break; }
done
[[ -n "${REPO:-}" ]] || { echo "Could not find scripts/config.sh"; exit 1; }
cd "$REPO"

# ---- settings you must fill in ---------------------------------------------
# GTDB metadata table. Large and re-downloadable, so it belongs in $WORK,
# not in the repo. Reads either the .gz or the unpacked .tsv.
if [[ -z "${METADATA:-}" ]]; then
  for _m in "$WORK/bac120_metadata_r232.tsv.gz" \
            "$WORK/bac120_metadata_r232.tsv" \
            "bac120_metadata_r232.tsv.gz" \
            "bac120_metadata_r232.tsv"; do
    [[ -f "$_m" ]] && { METADATA="$_m"; break; }
  done
fi
[[ -n "${METADATA:-}" && -f "$METADATA" ]] || {
  echo "Cannot find the GTDB metadata table. Put it in $WORK or set METADATA=."
  exit 1
}
echo "[metadata] $METADATA"

# Exact GTDB species names, copied from 15_gtdb_putida_clusters.py output.
# Do NOT guess these. The P. putida one must be the cluster holding the type
# strain, confirmed against LPSN.
# Confirmed from GTDB R232 metadata: Aquipseudomonas putida holds ATCC 12633
# (11 type-material genomes). Aquipseudomonas alloputida holds Kh7 and KT2440.
PUTIDA_SS="Aquipseudomonas putida"
ALLOPUTIDA="Aquipseudomonas alloputida"

# Your own NCBI-label accession list from the original analysis (110 genomes).
# Leave empty only if you want it derived from GTDB's copy of the NCBI name,
# which gives a different, much larger set.
NCBI_LABEL_LIST="${NCBI_LABEL_LIST:-data/lists/mixed_gtdb.csv}"

# CORES, WORK and SEED come from scripts/config.sh.
THREADS="${CORES:-$(nproc 2>/dev/null || echo 4)}"
OUTDIR="results/extension"
GENOMEDIR="$WORK/extension_genomes"

# Cap per GTDB species. The full union is ~358 genomes = ~64,000 pairs, which
# is too much. 40 gives roughly 120 genomes and ~7,000 pairs. Type strains,
# KT2440 and GTDB representatives are kept regardless of the cap.
MAX_PER_SPECIES=40
# ----------------------------------------------------------------------------

S=scripts
mkdir -p "$OUTDIR"

echo "=============================================================="
echo "STEPS 1-2  which GTDB cluster is P. putida, and how many genomes"
echo "=============================================================="
python "$S/15_gtdb_putida_clusters.py" --metadata "$METADATA" --outdir "$OUTDIR"

cat <<'MSG'

--------------------------------------------------------------------
STOP HERE on the first run.

Read the output above, confirm the type strain against LPSN, then set
PUTIDA_SS and ALLOPUTIDA at the top of this script and run it again.

If the P. putida cluster has fewer than 10 genomes, it still goes in the
heatmap but gets no genoform score row, and the manuscript should say it
would not have met the survey's own 10-genome inclusion threshold.
--------------------------------------------------------------------

MSG
read -r -p "Species names set at the top of this script? [y/N] " ok
[[ "${ok:-n}" =~ ^[Yy]$ ]] || { echo "Stopping."; exit 0; }

echo
echo "=============================================================="
echo "STEP 3  build and deduplicate the three-group genome set"
echo "=============================================================="
LABEL_ARG=()
[[ -n "$NCBI_LABEL_LIST" ]] && LABEL_ARG=(--ncbi-label-list "$NCBI_LABEL_LIST")
python "$S/16_build_three_group_set.py" \
  --metadata "$METADATA" \
  --putida-species "$PUTIDA_SS" \
  --alloputida-species "$ALLOPUTIDA" \
  --outdir "$OUTDIR" --genomedir "$GENOMEDIR" \
  --max-per-species "$MAX_PER_SPECIES" \
  "${LABEL_ARG[@]}"

MANIFEST="$OUTDIR/genome_manifest.csv"

echo
echo "=============================================================="
echo "STEP 4  time one pair and size the job"
echo "=============================================================="
python "$S/17_allvsall_align.py" --manifest "$MANIFEST" --time-only --sample 5

echo
read -r -p "Run the full all-against-all now? [y/N] " ok
[[ "${ok:-n}" =~ ^[Yy]$ ]] || {
  echo "Stopping. To run it later, or to run it in pieces:"
  echo "  python $S/17_allvsall_align.py --manifest $MANIFEST --threads $THREADS"
  echo "  (add --limit 500 to do it in chunks; it resumes where it left off)"
  exit 0
}

echo
echo "=============================================================="
echo "STEP 5  all-against-all alignment"
echo "=============================================================="
python "$S/17_allvsall_align.py" --manifest "$MANIFEST" --threads "$THREADS"

echo
echo "=============================================================="
echo "STEP 6  ordering for the rows and columns"
echo "=============================================================="
python "$S/18_build_tree.py" --manifest "$MANIFEST"

echo
echo "=============================================================="
echo "STEP 7  the figure"
echo "=============================================================="
Rscript "$S/19_heatmap.R" --manifest "$MANIFEST"

echo
echo "Done. Outputs in $OUTDIR:"
echo "  genome_manifest.csv              which genome is in which group"
echo "  pair_metrics.tsv                 every pair, both coverage rules"
echo "  mash_distance_matrix.tsv         distances"
echo "  mash_dendrogram.newick           ordering (a distance tree)"
echo "  fig_heatmap_three_groups.pdf     the figure"
echo
echo "The caption numbers are printed at the end of step 7."
