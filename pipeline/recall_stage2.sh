#!/bin/sh
# Usage: recall_stage2.sh <deadline epoch> <db.fa> <out name> <query dir>...
# Homolog expansion for recall genomes with the yield run's settings
# (yield_stage2.sh): each query's top 100 segments by tier2.py, then the ids in
# <query dir>/extra_ids.txt (segments of known RNAs and covariation-supported
# paper motifs ranked below 100, expanded only to diagnose what the budget
# loses). Three expand.py processes, one thread each, --gate 2, -Z 353.2.
# Results go to <query dir>/<out name>; a query whose segments are all expanded
# gets <query dir>/<out name>.done, which recall_eval.sh waits for. Everything
# resumes, and no segment starts within six minutes of the deadline.
set -u
end=$1; db=$2; name=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
left() { echo $(( end - $(date +%s) - 360 )); }
tax=$(cd "$here/.." && pwd)/data/work/tax.tsv
for q in "$@"; do
  for part in top extra; do
    [ "$(left)" -gt 60 ] || { echo "deadline reached at $(basename "$q") $part"; exit 0; }
    if [ "$part" = top ]; then
      ids=$(/usr/bin/python3 -I "$here/tier2.py" "$q" 2> /dev/null | head -100)
    else
      ids=$(cat "$q/extra_ids.txt" 2> /dev/null)
    fi
    [ -n "$ids" ] || continue
    todo=0
    for s in $ids; do [ -e "$q/$name/$s.json" ] || todo=$((todo + 1)); done
    [ "$todo" -gt 0 ] || continue
    for i in 1 2 3; do
      /usr/bin/python3 -I "$here/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 \
        --budget "$(left)" --out "$name" "$q" "$db" "$tax" $ids > /dev/null 2>> "$q/$name.log" &
    done
    wait
    todo=0
    for s in $ids; do [ -e "$q/$name/$s.json" ] || todo=$((todo + 1)); done
    echo "$(basename "$q") $part: $todo segments left"
    [ "$todo" -eq 0 ] || exit 0
  done
  touch "$q/$name.done"
done
echo "recall expansion done"
