#!/bin/sh
# Usage: blast_igrs.sh <threads> <budget seconds> <query dir>...
# For each query dir (data/recall/<query>), BLASTs the query genome's IGRs
# (../igr/<chrom>.igr.fa, chrom read from chrom.txt) against db/neighbors in
# chunks of 300 IGRs, then joins the chunks into hits.tsv.gz. Finished chunks
# are kept, and no chunk starts after the budget, so reruns resume.
set -eu
threads=$1; budget=$2; shift 2
deadline=$(( $(date +%s) + budget ))
for q in "$@"; do
  [ -e "$q/hits.tsv.gz" ] && continue
  chrom=$(cat "$q/chrom.txt")
  fa="$(dirname "$q")/igr/$chrom.igr.fa"
  mkdir -p "$q/chunks"
  # split into chunk_000.fa ... (two lines per record)
  [ -e "$q/chunks/split.done" ] || {
    awk -v d="$q/chunks" 'NR % 600 == 1 { f = sprintf("%s/chunk_%03d.fa", d, int(NR / 600)) } { print > f }' "$fa"
    touch "$q/chunks/split.done"
  }
  for c in "$q"/chunks/chunk_*.fa; do
    out="${c%.fa}.tsv.gz"
    [ -e "$out" ] && continue
    if [ "$(date +%s)" -ge "$deadline" ]; then
      echo "budget reached at $(basename "$q") $(basename "$c")"; exit 0
    fi
    blastn -task blastn -word_size 11 -evalue 1e-3 -query "$c" -db "$q/db/neighbors" \
      -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' \
      -max_target_seqs 2000 -max_hsps 3 -num_threads "$threads" | gzip > "$out.part"
    mv "$out.part" "$out"
  done
  cat "$q"/chunks/chunk_*.tsv.gz > "$q/hits.part.gz"
  mv "$q/hits.part.gz" "$q/hits.tsv.gz"
  printf 'blast done %s: %s hits\n' "$(basename "$q")" "$(gzip -dc "$q/hits.tsv.gz" | wc -l | tr -d ' ')"
done
echo "blast run finished"
