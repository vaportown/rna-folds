#!/bin/sh
# Usage: recall_eval.sh <deadline epoch> <out name> <query dir>...
# Evaluation of recall genomes whose homolog expansion is finished
# (<query dir>/<out name>.done, written by recall_stage2.sh):
#   1. gene context of the expanded hits, with genus counts (exp_context.py --tax);
#   2. the full-Rfam scan of every segment with a significant pair (rfam_full.py,
#      E <= 1e-5);
#   3. the tRNA and tmRNA genes under the homologs of every segment at L3
#      (trna_check.py against work/igrdb/test.fa, or t632.fa for exp_t632);
#   4. the second-look checks of the same segments (triage.py: RNAcode,
#      guide-RNA boxes, neighbouring rRNA, mobile-element and annotated genes),
#      <query dir>/<out name>.triage.tsv;
#   5. the candidate table, data/recall/candidates_<n>.tsv (candidates.py);
#   6. the novelty check of every expanded segment against the published motifs
#      and Rfam's HMMs, data/recall/novelty_<n>.rfam.tsv (novelty.py --all with
#      data/work/novelty/refs_rfam.hmm);
#   7. the recall tables, data/work/eval/<out name>_<n>.* and .txt (evaluate.py).
# <n> is the genome's number in the 2024 paper, the part of the query dir's name
# before the first dash. Each step writes a marker (<output>.done) only when it
# succeeds, so a run cut off by the deadline resumes where it stopped; no step
# starts within five minutes of the deadline. A step runs again when an
# expansion summary (<query dir>/<out name>/*.json) or the previous step's
# marker is newer than its own marker, so segments expanded after a genome's
# tables were made (a longer segment list, a new step) reach every table.
set -u
end=$1; name=$2; shift 2
here=$(cd "$(dirname "$0")" && pwd)
data=$(cd "$here/../data" && pwd)
left() { echo $(( end - $(date +%s) - 300 )); }
# fresh <marker>: it exists and is newer than the previous step's marker
# ($prev) and than every expansion summary of the query
fresh() {
  [ -e "$1" ] || return 1
  [ -z "$prev" ] || [ ! "$prev" -nt "$1" ] || return 1
  [ -z "$(find "$q/$name" -name '*.json' -newer "$1" 2> /dev/null | head -1)" ]
}
# step <marker> <command...>: run unless fresh; print the last line of its output
step() {
  m=$1; shift
  if fresh "$m"; then prev=$m; return 0; fi
  [ "$(left)" -gt 60 ] || { echo "deadline reached before $(basename "$m" .done)"; return 1; }
  if "$@" > "$m.log" 2>&1; then
    touch "$m"; prev=$m; ran=1; tail -1 "$m.log"
  else
    echo "failed ($?): $*"; tail -3 "$m.log"; return 1
  fi
}
for q in "$@"; do
  b=$(basename "$q"); n=${b%%-*}; root=$(dirname "$q")
  [ -e "$q/$name.done" ] || { echo "$b: expansion not finished"; continue; }
  prev=""; ran=0
  acc=$(cat "$q/chrom.txt")
  step "$q/$name.context.done" /usr/bin/python3 -I "$here/exp_context.py" "$q" "$name" "$data/genomes" \
    --annot "$root/annot/$acc.genes.tsv" --tax "$data/work/tax.tsv" --threads 3 || continue
  step "$q/rfam_full.done" /usr/bin/python3 -I "$here/rfam_full.py" "$q" "$data/ref/rfam-15.1" \
    --exp "$name" --cpu 3 || continue
  db=$data/work/igrdb/test.fa
  [ "$name" = exp_t632 ] && db=$data/work/igrdb/t632.fa
  # trna2: the second search settings (trna_check.py SEARCH); genomes checked
  # with the first are checked again
  step "$q/$name.trna2.done" /usr/bin/python3 -I "$here/trna_check.py" "$q" "$name" "$db" \
    "$data/ref/rfam-15.1/Rfam.cm" --cpu 3 --budget "$(left)" || continue
  step "$q/$name.triage.done" /usr/bin/python3 -I "$here/triage.py" "$q" "$name" "$q/$name.triage.tsv" \
    --budget "$(left)" || continue
  step "$root/candidates_$n.tsv.done" /usr/bin/python3 -I "$here/candidates.py" "$root" \
    "$root/candidates_$n.tsv" "$q" --exp "$name" || continue
  step "$root/novelty_$n.rfam.tsv.done" /usr/bin/python3 -I "$here/novelty.py" "$root/novelty_$n.rfam.tsv" \
    "$data/work/novelty/refs_rfam.hmm" "$root" "$root/candidates_$n.tsv" --exp "$name" --all --cpu 3 || continue
  mkdir -p "$data/work/eval"
  step "$data/work/eval/${name}_$n.done" /usr/bin/python3 -I "$here/evaluate.py" "$root" \
    "$data/work/nar2024_motifs.tsv" "$data/work/eval/${name}_$n" "$b" --exp "$name" || continue
  [ "$ran" -eq 1 ] || continue
  cp "$data/work/eval/${name}_$n.done.log" "$data/work/eval/${name}_$n.txt"
  echo "$b: evaluated"
done
