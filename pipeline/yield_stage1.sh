#!/bin/sh
# Usage: yield_stage1.sh <deadline epoch> <query dir>...
# Stage 1 for yield-run queries (data/yield/<query>, chrom.txt holding the
# assembly accession): Prodigal for the query and its neighbours, the query's
# IGRs, the Rfam control scan (66 models, as for the recall genomes), NCBI gene
# names, the neighbours' BLAST database, BLAST, segments and gene context.
# Every step resumes from what is on disk: a step's marker file (<output>.done)
# is written only after it succeeds, so a step cut off by the deadline or a
# killed run runs again in full. A query whose genomes are not all fetched
# yet is skipped, and no step starts within three minutes of the deadline.
set -u
end=$1; shift
here=$(cd "$(dirname "$0")" && pwd)
E=${RNA_FOLDS_TOOLS:-$(t=$(command -v cmsearch) && dirname "$t")}
left() { echo $(( end - $(date +%s) - 180 )); }
# step <marker> <command...>: run once; print the last line of its output
step() {
  m=$1; shift
  [ -e "$m" ] && return 0
  if "$@" > "$m.log" 2>&1; then
    touch "$m"; tail -1 "$m.log"
  else
    echo "failed ($?): $*"; tail -3 "$m.log"; return 1
  fi
}
for q in "$@"; do
  name=$(basename "$q"); root=$(dirname "$q"); data=$(dirname "$root"); G=$data/genomes
  [ "$(left)" -gt 60 ] || { echo "deadline reached before $name"; exit 0; }
  [ -e "$q/context.done" ] && continue
  acc=$(cat "$q/chrom.txt")
  genomes="$acc $(tail -n +2 "$q/neighbors.tsv" | cut -f1)"
  miss=0
  for a in $genomes; do [ -e "$G/$a.fna.gz" ] || miss=$((miss + 1)); done
  [ "$miss" -eq 0 ] || { echo "$name: $miss genomes not fetched yet"; continue; }
  printf 'accession\n%s\n' "$acc" > "$q/self.tsv"
  "$here/prodigal_all.sh" "$G" 3 "$(left)" "$q/self.tsv" "$q/neighbors.tsv" > /dev/null
  nogff=0
  for a in $genomes; do [ -e "$G/$a.gff.gz" ] || nogff=$((nogff + 1)); done
  [ "$nogff" -eq 0 ] || { echo "$name: $nogff genomes without gene calls yet"; continue; }
  mkdir -p "$root/igr" "$root/rfam" "$root/annot"
  step "$root/igr/$acc.done" /usr/bin/python3 -I "$here/igrs.py" "$G/$acc.fna.gz" "$G/$acc.gff.gz" \
    "$root/igr/$acc" || continue
  [ "$(left)" -gt 60 ] || { echo "deadline reached before the Rfam scan of $name"; exit 0; }
  if [ ! -s "$root/rfam/$acc.ctl.tbl" ]; then
    C=$data/ref/rfam-15.1/controls
    "$E/cmscan" --rfam --cut_ga --nohmmonly --fmt 2 --clanin "$C/Rfam.clanin" --oclan --cpu 3 \
      --tblout "$root/rfam/$acc.ctl.tbl.part" -o /dev/null "$C/controls.cm" \
      "$root/igr/$acc.igr.fa" && mv "$root/rfam/$acc.ctl.tbl.part" "$root/rfam/$acc.ctl.tbl"
  fi
  if [ ! -e "$root/annot/$acc.genes.tsv" ]; then
    reps=$(gzip -dc "$G/$acc.fna.gz" | sed -n 's/^>\([^ ]*\).*/\1/p')
    mkdir -p "$root/annot/$acc"
    /usr/bin/python3 -I "$here/fetch_annotation.py" "$root/annot/$acc" $reps > /dev/null 2>&1
    {
      printf 'start\tend\tstrand\tkind\tlocus_tag\tgene\tproduct\n'
      for r in $reps; do
        [ -s "$root/annot/$acc/$r.genes.tsv" ] && tail -n +2 "$root/annot/$acc/$r.genes.tsv"
      done
    } > "$root/annot/$acc.genes.tsv.part" && mv "$root/annot/$acc.genes.tsv.part" "$root/annot/$acc.genes.tsv"
  fi
  mkdir -p "$q/db"
  step "$q/db/neighbors.done" /usr/bin/python3 -I "$here/blastdb.py" "$q/neighbors.tsv" "$G" "$q/db" \
    || continue
  [ "$(left)" -gt 60 ] || { echo "deadline reached before BLAST of $name"; exit 0; }
  "$here/blast_igrs.sh" 3 "$(left)" "$q"
  [ -e "$q/hits.tsv.gz" ] || continue
  step "$q/segments.done" /usr/bin/python3 -I "$here/segments.py" "$q" "$root/igr" "$G" || continue
  [ "$(left)" -gt 60 ] || { echo "deadline reached before gene context of $name"; exit 0; }
  step "$q/context.done" /usr/bin/python3 -I "$here/context.py" "$q" "$G" \
    "$root/annot/$acc.genes.tsv" --threads 3 || continue
  echo "$name: stage 1 done"
done
