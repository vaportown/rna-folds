#!/bin/sh
# leaders_stage.sh <out dir> <gene> <group>...: leaders.py collect for one gene
# across the genomes of each listed group's database (data/yield/igrdb/<group>.fa.list,
# which has no header), with the probe <out dir>/<gene>.probe.faa. One proteome per
# group, cached as <out dir>/<group>.faa. Outputs <out dir>/<gene>_<group>.{fa,tsv,m8}.
set -e
out=$1; gene=$2; shift 2
here=$(cd "$(dirname "$0")" && pwd)
data=$(cd "$here/../data" && pwd)
for g in "$@"; do
  list=$out/$g.list.tsv
  if [ ! -s "$list" ]; then
    { echo accession; cat "$data/yield/igrdb/$g.fa.list"; } > "$list.part" && mv "$list.part" "$list"
  fi
  [ -s "$out/${gene}_$g.tsv" ] && continue
  /usr/bin/python3 -I "$here/leaders.py" collect "$out/${gene}_$g" "$out/$gene.probe.faa" "$list" \
    "$out/$g.faa" "$data/yield/tax.tsv" --store "$data/genomes" --threads 3
done
