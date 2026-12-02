#!/bin/sh
# archaea_long_q.sh <deadline epoch> <query dir> [<query dir> ...]
#
# archaea_finish.sh's long mode for the given queries only, so a second run can
# take y28's long segments while the first works through y24's and y27's.
# expand.py claims each segment with a flock (<id>.json.lock), so two runs never
# expand the same segment: a claimed one is skipped. Options are archaea_finish.sh's.
set -u
end=$1; shift
ROOT=${RNA_FOLDS_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
P=$ROOT/pipeline
Y=${RNA_FOLDS_DATA:-$ROOT/data}/yield
db=$Y/igrdb/archaea.fa
tax=$Y/tax.tsv
left() { echo $(( end - $(date +%s) - 360 )); }
seglen() { s=${1%_f}; b=${s##*_}; s=${s%_*}; a=${s##*_}; echo $(( b - a + 1 )); }
for q in "$@"; do
  name=$(basename "$q")
  [ -e "$q/rfam_pre.done" ] || { echo "$name: rfam_pre not run yet"; continue; }
  for s in $(sed -n 1,60p "$q/tier2.txt"); do
    [ -e "$q/exp_archaea/$s.json" ] && continue
    [ "$(seglen "$s")" -gt 600 ] || continue
    [ "$(left)" -gt 300 ] || { echo "less than 5 minutes left: $name $s waits"; exit 0; }
    t0=$(date +%s)
    /usr/bin/python3 -I "$P/expand.py" --rounds 2 --gate 2 --cpu 6 --Z 353.2 --budget "$(left)" \
      --out exp_archaea "$q" "$db" "$tax" "$s" > /dev/null 2>> "$q/exp_archaea.log"
    if [ -e "$q/exp_archaea/$s.json" ]; then
      echo "$name $s ($(seglen "$s") nt) done in $(( $(date +%s) - t0 )) s"
    else
      echo "$name $s ($(seglen "$s") nt) not finished after $(( $(date +%s) - t0 )) s"
    fi
  done
done
echo "long segments of the given queries: none left to start"
