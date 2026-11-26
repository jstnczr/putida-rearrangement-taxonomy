#!/usr/bin/env bash
# Step 2: download every candidate genome from NCBI and keep only the chromosome
# (the longest sequence in each file; plasmids are dropped).
# Safe to stop and rerun: genomes already extracted are reused.
# Output: $WORK/chrom/<accession>.fna  and  data/lists/download_log.tsv
set -uo pipefail
source "$(dirname "$0")/config.sh"

mkdir -p "$WORK/download" "$WORK/chrom"
cd "$WORK/download"

if [ ! -f genomes.zip ]; then
  datasets download genome accession \
    --inputfile "$REPO/data/lists/download_accessions.txt" \
    --include genome --filename genomes.zip
fi
echo "Unpacking genomes.zip ..."
unzip -oq genomes.zip

log="$REPO/data/lists/download_log.tsv"
printf "accession\tchromosome_bp\tstatus\n" > "$log"
tmp="$WORK/download/.sorted.tmp.fna"
total=$(grep -c . "$REPO/data/lists/download_accessions.txt")
i=0

while read -r acc; do
  [ -z "$acc" ] && continue
  i=$((i + 1))
  out="$WORK/chrom/$acc.fna"

  if [ ! -s "$out" ]; then
    fna=$(find "ncbi_dataset/data/$acc" -name '*.fna' 2>/dev/null | head -1)
    if [ -z "$fna" ]; then
      printf "%s\tNA\tnot_downloaded\n" "$acc" >> "$log"
      echo "[$i/$total] $acc  MISSING from the download"
      continue
    fi
    # longest record = chromosome. Sorted to a file first, so a closed pipe
    # cannot kill the run partway through.
    seqkit sort -l -r "$fna" -o "$tmp" 2>/dev/null
    seqkit head -n 1 "$tmp" 2>/dev/null \
      | seqkit replace -p '^(\S+).*' -r "$acc" > "$out" 2>/dev/null
    rm -f "$tmp"
  fi

  if [ ! -s "$out" ]; then
    printf "%s\tNA\textract_failed\n" "$acc" >> "$log"
    echo "[$i/$total] $acc  EXTRACT FAILED"
    continue
  fi
  len=$(seqkit fx2tab -n -l "$out" 2>/dev/null | cut -f2)
  printf "%s\t%s\tok\n" "$acc" "${len:-NA}" >> "$log"
  [ $((i % 20)) -eq 0 ] && echo "[$i/$total] chromosomes extracted"
done < "$REPO/data/lists/download_accessions.txt"

ok=$(grep -c $'\tok$' "$log" || true)
echo "Chromosomes ready: $ok of $total"
if [ "$ok" -eq 0 ]; then
  echo "ERROR: nothing was extracted. Check $WORK/download/ncbi_dataset/data"
  exit 1
fi
