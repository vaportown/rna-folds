#!/bin/sh
# effect_fold.sh <lead> <hits.fa> <structure cm> <out dir>
# align_effect.py (sequence-only, structure and MAFFT alignments of the same
# held-out hits, each tested with R-scape on the frozen pairs), then CaCoFold
# on the two sequence-only alignments (R-scape --cacofold; the given structure
# is only compared, not used). Run from data/. Steps already done are skipped.
set -eu
lead=$1; hits=$2; cm=$3; out=$4
ROOT=${RNA_FOLDS_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
R=${RNA_FOLDS_TOOLS:+$RNA_FOLDS_TOOLS/}R-scape
[ -s "$out/report.txt" ] || {
  /usr/bin/python3 -I "$ROOT/analysis/align_effect.py" "$ROOT" "$lead" "$hits" "$cm" "$out" > "$out/report.tmp"
  mv "$out/report.tmp" "$out/report.txt"
}
cat "$out/report.txt"
for t in seqonly mafft; do
  d=$out/fold_$t
  [ -s "$d/$t.cacofold.sto" ] && continue
  mkdir -p "$d"
  ( cd "$d" && "$R" --cacofold --outdir . --outname "$t" "../$t.test.sto" > "$t.fold.out" 2>&1 )
  grep -E "^# MSA|^# GTp" "$d/$t.fold.out" | sed "s/^/$t fold: /"
done
echo "effect_fold done: $out"
