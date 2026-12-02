#!/bin/sh
# Usage: stage1.sh <budget seconds> <query dir>...
# Gene calls for each query's neighbours, then BLAST of its IGRs, query by
# query in the order given, so the first queries are ready for the segment
# step early. Both steps resume, and nothing new starts after the budget.
set -eu
budget=$1; shift
here=$(cd "$(dirname "$0")" && pwd)
end=$(( $(date +%s) + budget ))
for q in "$@"; do
  left=$(( end - $(date +%s) ))
  [ "$left" -gt 0 ] || { echo "budget reached before $(basename "$q")"; exit 0; }
  "$here/prodigal_all.sh" "$(dirname "$(dirname "$q")")/genomes" 3 "$left" "$q/neighbors.tsv" | sed "s#^#$(basename "$q") #"
  left=$(( end - $(date +%s) ))
  [ "$left" -gt 0 ] || { echo "budget reached before blast $(basename "$q")"; exit 0; }
  "$here/blast_igrs.sh" 3 "$left" "$q"
done
echo "stage1 finished"
