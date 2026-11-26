#!/usr/bin/env bash
# Align one pair of chromosomes. Called by 05_align.sh; not run directly.
# Settings match generate_nucmer_commands() in D'Iorio and Dewar (2022), RASR_functions.R:
#   nucmer --mum --maxgap=500 --mincluster=100, then delta-filter -r -q
# Args: pool nameA nameB fileA fileB
set -euo pipefail
pool=$1; a=$2; b=$3; fa=$4; fb=$5
out="$WORK/coords/$pool"
mkdir -p "$out"
prefix="$out/${a}__${b}"
[ -s "$prefix.coords" ] && exit 0          # already done

nucmer --mum --maxgap=500 --mincluster=100 -p "$prefix" "$fa" "$fb" 2>/dev/null
delta-filter -r -q "$prefix.delta" > "$prefix.filtered.delta"
# columns: S1 E1 S2 E2 LEN1 LEN2 %IDY LENR LENQ COVR COVQ TAGR TAGQ
show-coords -T -H -r -c -l "$prefix.filtered.delta" > "$prefix.coords.tmp"
mv "$prefix.coords.tmp" "$prefix.coords"
# an empty alignment still needs a marker file so the pair counts as done
[ -s "$prefix.coords" ] || echo "#no_alignments" > "$prefix.coords"
rm -f "$prefix.delta" "$prefix.filtered.delta"
