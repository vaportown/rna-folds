#!/bin/sh
# run_list.sh <end epoch> <genome store> <out dir> <runs.tsv> [reads per stream]
# Like run_all.sh, for any runs file. One row per FASTQ stream (a paired run's
# two mates are two rows): run, label, genome, contig, lo, hi, url. Each stream
# is read from ENA (first <reads> reads, default 8,000,000) and mapped to the
# window by window_map.py; a stream whose .summary exists is skipped, and none
# starts within 700 s of <end>.
end=$1; store=$2; out=$3; runs=$4; n=${5:-8000000}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
grep -v '^#' "$runs" | while IFS="$(printf '\t')" read -r run label acc contig lo hi url; do
  [ -s "$out/$run.summary" ] && continue
  left=$(( end - $(date +%s) )); if [ "$left" -lt 700 ]; then echo "deadline near: $run left for later"; exit 0; fi
  t0=$(date +%s)
  curl -s -A 'research-client/1.0' "$url" | gzip -dc 2>/dev/null | head -n $(( 4 * n )) |
    /usr/bin/python3 -I "$here/window_map.py" "$store/$acc.fna.gz" "$contig" "$lo" "$hi" "$out/$run.part" &&
    mv "$out/$run.part.cov.tsv" "$out/$run.cov.tsv" && mv "$out/$run.part.summary" "$out/$run.summary" &&
    echo "$run $label done in $(( $(date +%s) - t0 )) s: $(sed -n 2,3p "$out/$run.summary" | tr '\n' ' ')"
done
