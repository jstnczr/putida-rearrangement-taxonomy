#!/usr/bin/env bash
# Step 2: download every candidate genome from NCBI and keep only the chromosome
# (the longest sequence in each file; plasmids are dropped).
# Output: $WORK/chrom/<accession>.fna  and  data/lists/download_log.tsv
set -euo pipefail
source "$(dirname "$0")/config.sh"

mkdir -p "$WORK/download" "$WORK/chrom"
cd "$WORK/download"

if [ ! -f genomes.zip ]; then
  datasets download genome accession \
    --inputfile "$REPO/data/lists/download_accessions.txt" \
    --include genome --filename genomes.zip
fi
unzip -oq genomes.zip

log="$REPO/data/lists/download_log.tsv"
printf "accession\tchromosome_bp\tstatus\n" > "$log"
while read -r acc; do
  fna=$(ls ncbi_dataset/data/"$acc"/*.fna 2>/dev/null | head -1 || true)
  if [ -z "$fna" ]; then
    printf "%s\tNA\tnot_downloaded\n" "$acc" >> "$log"
    continue
  fi
  # longest record = chromosome
  seqkit sort -l -r "$fna" 2>/dev/null | seqkit head -n 1 \
    | seqkit replace -p '^(\S+).*' -r "$acc" > "$WORK/chrom/$acc.fna"
  len=$(seqkit fx2tab -n -l "$WORK/chrom/$acc.fna" | cut -f2)
  printf "%s\t%s\tok\n" "$acc" "$len" >> "$log"
done < "$REPO/data/lists/download_accessions.txt"

echo "Downloaded: $(grep -c $'\tok$' "$log")  Missing: $(grep -c not_downloaded "$log" || true)"
