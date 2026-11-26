#!/usr/bin/env bash
# Step 5: align every pair of genomes within each pool, plus KT2440 against each control.
# Uses MUMmer (nucmer -> delta-filter -r -q -> show-coords), as in D'Iorio and Dewar.
# Safe to stop and restart: finished pairs are skipped.
# Output: $WORK/coords/<pool>/<A>__<B>.coords  and  data/lists/pairs.tsv
set -euo pipefail
source "$(dirname "$0")/config.sh"

pairs="$REPO/data/lists/pairs.tsv"
printf "pool\tA\tB\tfileA\tfileB\n" > "$pairs"

for pool in mixed alloputida; do
  # column number of file_accession, then list the pool's genomes
  col=$(head -1 "$REPO/data/lists/pool_$pool.tsv" | tr '\t' '\n' | grep -n -x file_accession | cut -d: -f1)
  mapfile -t accs < <(tail -n +2 "$REPO/data/lists/pool_$pool.tsv" | cut -f"$col")
  for ((i=0; i<${#accs[@]}; i++)); do
    for ((j=i+1; j<${#accs[@]}; j++)); do
      a=${accs[$i]}; b=${accs[$j]}
      printf "%s\t%s\t%s\t%s\t%s\n" "$pool" "$a" "$b" "$WORK/chrom/$a.fna" "$WORK/chrom/$b.fna" >> "$pairs"
    done
  done
done

kt="GCF_000007565.2"
tail -n +2 "$REPO/data/lists/controls.tsv" | while IFS=$'\t' read -r name file expected; do
  printf "controls\t%s\t%s\t%s\t%s\n" "$kt" "$name" "$WORK/chrom/$kt.fna" "$file" >> "$pairs"
done

echo "Pairs to align: $(($(wc -l < "$pairs") - 1)) using $CORES cores"
tail -n +2 "$pairs" | parallel -j "$CORES" --colsep '\t' --bar \
  bash "$REPO/scripts/align_pair.sh" {1} {2} {3} {4} {5}
echo "Done. Coordinate files are in $WORK/coords"
