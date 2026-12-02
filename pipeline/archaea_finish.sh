#!/bin/sh
# archaea_finish.sh <deadline epoch> long|ordinary
#
# Finishes the archaea group's wave 1 (tier2 ranks 1-60) for y23, y24, y27 and
# y28, the four archaea queries whose expansion had started when the work
# turned to depth over breadth (2026-11-30: no new genomes; y25, y26, y29 and
# y30 never started stage 2 and stay out). expand.py runs with the options
# yield_stage2.sh gives it; only the thread count differs, and Infernal's
# results do not depend on it.
#
#   long      segments longer than 600 nt, one at a time with --cpu 6, which
#             expand.py lowers for cmalign to what memory holds (up to 4 GB a
#             thread, cmalign's --mxsize). A segment whose tool is killed or
#             runs out of memory stops this mode with status 3. At one
#             thread a long segment's cmalign outlasts what is left of a
#             29-minute chunk after admission, so each chunk killed it, the
#             next restarted it from round 1, and yield_stage2.sh, which stops
#             at the first query with segments left, never reached the queries
#             after it. Even at 6 threads one round's cmalign can outlast a
#             chunk (y24's 854-nt segment: 187 sequences in 14 minutes, then
#             340), so since 2026-11-30 expand.py aligns long models in batches
#             of 30 and keeps finished batches across runs. None starts with
#             less than 5 minutes left. y28's wait until its rfam_pre step has
#             run.
#   ordinary  y28's rfam_pre step (once, as yield_stage2.sh runs it for every
#             query; y28's expansion began before that step existed), then its
#             other unexpanded segments, three expand.py processes at one
#             thread, as yield_stage2.sh runs them.
#
# Afterwards yield_stage2.sh over the four queries does the gene context, the
# scans and the archaea tables.
set -u
end=$1; mode=$2
ROOT=${RNA_FOLDS_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
P=$ROOT/pipeline
Y=${RNA_FOLDS_DATA:-$ROOT/data}/yield
DATA=${RNA_FOLDS_DATA:-$ROOT/data}
db=$Y/igrdb/archaea.fa
tax=$Y/tax.tsv
Q24=$Y/y24-Acidianus_sulfidivorans_JP7
Q27=$Y/y27-Methanosalsum_zhilinae_DSM_4017
Q28=$Y/y28-Methanoculleus_receptaculi
left() { echo $(( end - $(date +%s) - 360 )); }
# q00980_2175005_2175858 or q00564_1131318_1131603_f -> length in nt
seglen() { s=${1%_f}; b=${s##*_}; s=${s%_*}; a=${s##*_}; echo $(( b - a + 1 )); }
# todo <query dir> long|ordinary: unexpanded wave-1 segments of that kind
todo() {
  for s in $(sed -n 1,60p "$1/tier2.txt"); do
    [ -e "$1/exp_archaea/$s.json" ] && continue
    n=$(seglen "$s")
    if [ "$2" = long ]; then
      [ "$n" -gt 600 ] && echo "$s"
    else
      [ "$n" -le 600 ] && echo "$s"
    fi
  done
  return 0
}

case $mode in
long)
  for q in $Q24 $Q27 $Q28; do
    name=$(basename "$q")
    if [ "$q" = "$Q28" ] && [ ! -e "$q/rfam_pre.done" ]; then
      echo "$name: rfam_pre not run yet, its long segments wait"
      continue
    fi
    for s in $(todo "$q" long); do
      [ "$(left)" -gt 300 ] || { echo "less than 5 minutes left: $name $s waits"; exit 0; }
      t0=$(date +%s)
      /usr/bin/python3 -I "$P/expand.py" --rounds 2 --gate 2 --cpu 6 --Z 353.2 --budget "$(left)" \
        --out exp_archaea "$q" "$db" "$tax" "$s" > /dev/null 2>> "$q/exp_archaea.log"
      rc=$?
      if [ -e "$q/exp_archaea/$s.json" ]; then
        echo "$name $s ($(seglen "$s") nt) done in $(( $(date +%s) - t0 )) s: $(tail -n 1 "$q/exp_archaea.log" | cut -c1-200)"
      elif [ "$rc" -eq 3 ]; then
        echo "$name $s ($(seglen "$s") nt) failed after $(( $(date +%s) - t0 )) s: a tool was killed or ran out of memory: $(tail -n 1 "$q/exp_archaea.log" | cut -c1-200)"
        exit 3
      else
        echo "$name $s ($(seglen "$s") nt) not finished after $(( $(date +%s) - t0 )) s"
      fi
    done
  done
  echo "long segments: none left to start"
  ;;
ordinary)
  q=$Q28
  if [ ! -e "$q/rfam_pre.done" ]; then
    [ "$(left)" -gt 300 ] || { echo "deadline near: y28's rfam_pre waits"; exit 0; }
    /usr/bin/python3 -I "$P/rfam_pre.py" "$q" "$DATA/ref/rfam-15.1" --exp exp_archaea --cpu 3 \
      2>> "$q/exp_archaea.log" && touch "$q/rfam_pre.done" && echo "y28: rfam_pre done"
  fi
  [ -e "$q/rfam_pre.done" ] || { echo "y28: rfam_pre failed, see exp_archaea.log"; exit 1; }
  ids=$(todo "$q" ordinary)
  [ -n "$ids" ] || { echo "y28: no ordinary wave-1 segment left"; exit 0; }
  echo "y28: $(echo $ids | wc -w | tr -d ' ') ordinary wave-1 segments to expand"
  pids=
  for i in 1 2 3; do
    /usr/bin/python3 -I "$P/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 --budget "$(left)" \
      --out exp_archaea "$q" "$db" "$tax" $ids > /dev/null 2>> "$q/exp_archaea.log" &
    pids="$pids $!"
  done
  killed=0
  for pid in $pids; do
    wait "$pid" || { [ $? -eq 3 ] && killed=1; }
  done
  echo "y28: $(todo "$q" ordinary | wc -l | tr -d ' ') ordinary wave-1 segments left," \
    "$(todo "$q" long | wc -l | tr -d ' ') long"
  [ "$killed" -eq 0 ] || { echo "y28: failed: a tool was killed or ran out of memory, see exp_archaea.log"; exit 3; }
  ;;
*)
  echo "usage: archaea_finish.sh <deadline epoch> long|ordinary"; exit 2 ;;
esac
