#!/bin/sh
# Usage: run_all.sh <deadline epoch> <genome store> <out dir> [reads per run, default 6000000]
# Streams each run of runs.tsv from ENA (first N reads only, nothing stored) through
# window_map.py. Skips runs already done (<out>/<run>.summary); starts a run only
# when at least 700 s remain before the deadline.
end=$1; store=$2; out=$3; n=${4:-6000000}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
grep -v '^#' "$here/runs.tsv" | while IFS="$(printf '\t')" read -r run label acc contig lo hi url; do
  [ -s "$out/$run.summary" ] && continue
  left=$(( end - $(date +%s) ))
  if [ "$left" -lt 700 ]; then echo "deadline near: $run left for later"; exit 0; fi
  t0=$(date +%s)
  curl -s -A 'research-client/1.0' "$url" | gzip -dc 2>/dev/null | head -n $(( 4 * n )) |
    /usr/bin/python3 -I "$here/window_map.py" "$store/$acc.fna.gz" "$contig" "$lo" "$hi" "$out/$run.part" &&
    mv "$out/$run.part.cov.tsv" "$out/$run.cov.tsv" && mv "$out/$run.part.summary" "$out/$run.summary" &&
    echo "$run $label done in $(( $(date +%s) - t0 )) s: $(sed -n 3p "$out/$run.summary")"
done
echo "all runs listed are done or deferred"
