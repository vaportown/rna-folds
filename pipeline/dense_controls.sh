#!/bin/sh
# Usage: dense_controls.sh <deadline epoch> <name> <group> <add.tsv> <count> <query dir>...
# Coding-window negative controls for the class-dense second look
# (dense_stage.sh <name>). Coding sequence carries no conserved RNA structure,
# so a window inside a gene that reaches L3 is a false call. The question is
# whether a class-dense database makes such calls more common, as it may lift
# the real segments: a gain among the real segments counts only beside the
# controls' gain.
#
# Per query, in <query dir>/cdsctl and as in the recall run: 200 random 150-nt
# windows from the middles of long genes (cds_controls.py pick, its default
# seed), BLAST against the query's neighbours (db/neighbors, the settings of
# blast_igrs.sh), and each species' best hit with 15 nt of flank
# (cds_controls.py collect). Then two gene-family databases (cds_family.py
# family --name) from two proteomes restricted to the class of the added
# genomes, because the segments a denser database could lift are confined to
# the class: "sparse" holds the class's genomes in the group database
# (data/yield/igrdb/<group>.fa.list), "dense" those plus the genomes in
# <add.tsv>. The first <count> windows of a fixed random order (cdsctl/order.txt,
# seeded with the query's number) are expanded against both with the settings
# of the real segments (expand.py --rounds 2 --gate 2 --Z 353.2 --start cdsctl,
# three processes of one thread), into cdsctl/<name>_sparse and
# cdsctl/<name>_dense, in batches of 15 windows, sparse then dense, so a
# deadline leaves paired results. Every step resumes, and no window starts
# within six minutes of the deadline. dense_compare.py reads the results.
# EXPAND_KINDS=sparse expands against the sparse database only (both are still
# built): the held-out test freezes the sparse run (prereg.py --coding) and
# searches the dense database itself.
set -u
end=$1; name=$2; group=$3; add=$4; count=$5; shift 5
here=$(cd "$(dirname "$0")" && pwd)
left() { echo $(( end - $(date +%s) - 360 )); }
root=$(cd "$(dirname "$1")" && pwd); data=$(dirname "$root"); G=$data/genomes
dd=$data/work/dense
mkdir -p "$dd"
tax=$dd/$name.tax.tsv
if [ ! -s "$tax" ]; then
  { cat "$root/tax.tsv"; tail -n +2 "$add" | cut -f1,7; } | sort -u > "$tax.part.$$" &&
    mv "$tax.part.$$" "$tax"
fi
# the class of the added genomes (the most common one, should they differ)
cls=$(tail -n +2 "$add" | cut -f7 | tr ';' '\n' | grep '^c__' | sort | uniq -c | sort -rn |
  awk 'NR == 1 { print $2 }')
[ -n "$cls" ] || { echo "$name controls: no class in $add"; exit 1; }
# proteomes: the class's genomes in the group database, the added genomes, both
sparse=$dd/$name.sparse.faa
if [ ! -s "$sparse" ]; then
  [ "$(left)" -gt 300 ] || { echo "$name controls: deadline reached before the proteomes"; exit 0; }
  { echo accession
    awk -F'\t' -v c=";$cls;" 'NR == FNR { if (index($2, c)) want[$1] = 1; next } ($1 in want)' \
      "$tax" "$root/igrdb/$group.fa.list"
  } > "$dd/$name.sparse.tsv"
  /usr/bin/python3 -I "$here/cds_family.py" proteome "$G" "$dd/$name.sparse.tsv" "$sparse" 2>&1 | tail -1
fi
if [ ! -s "$dd/$name.dense.faa" ]; then
  # the added genomes' gene calls come from dense_stage.sh; a proteome built
  # before they all exist would silently lack genomes
  n=$(tail -n +2 "$add" | cut -f1 | while read -r a; do [ -s "$G/$a.gff.gz" ] || echo "$a"; done | wc -l | tr -d ' ')
  [ "$n" -eq 0 ] || { echo "$name controls: $n added genomes without gene calls (dense_stage.sh makes them)"; exit 0; }
  [ -s "$dd/$name.add.faa" ] ||
    /usr/bin/python3 -I "$here/cds_family.py" proteome "$G" "$add" "$dd/$name.add.faa" 2>&1 | tail -1
  cat "$sparse" "$dd/$name.add.faa" > "$dd/$name.dense.faa.part" &&
    mv "$dd/$name.dense.faa.part" "$dd/$name.dense.faa"
fi
for q in "$@"; do
  qn=$(basename "$q"); c=$q/cdsctl
  n=${qn%%-*}; n=${n#y}
  [ "$(left)" -gt 300 ] || { echo "$name controls: deadline reached at $qn"; exit 0; }
  [ -s "$c/windows.fa" ] ||
    /usr/bin/python3 -I "$here/cds_controls.py" pick "$q" "$G" 200 150 2>&1 | tail -1
  if [ ! -s "$c/hits.tsv.gz" ]; then
    blastn -task blastn -word_size 11 -evalue 1e-3 -query "$c/windows.fa" -db "$q/db/neighbors" \
      -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' \
      -max_target_seqs 2000 -max_hsps 3 -num_threads 3 | gzip > "$c/hits.part.gz" &&
      mv "$c/hits.part.gz" "$c/hits.tsv.gz"
  fi
  [ -s "$c/segments.tsv" ] ||
    /usr/bin/python3 -I "$here/cds_controls.py" collect "$q" "$G" 2>&1 | tail -1
  for kind in sparse dense; do
    [ -s "$c/${name}_$kind.fa.ssi" ] ||
      /usr/bin/python3 -I "$here/cds_family.py" family "$q" "$G" "$dd/$name.$kind.faa" \
        --threads 3 --name "${name}_$kind" 2>&1 | tail -1
    [ -s "$c/${name}_$kind.fa.ssi" ] || { echo "$qn controls: no $kind gene families"; exit 1; }
  done
  if [ ! -s "$c/order.txt" ]; then
    /usr/bin/python3 -I -c '
import csv, random, sys
ids = sorted(r["segment"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"))
random.Random(int(sys.argv[2])).shuffle(ids)
print("\n".join(ids))' "$c/segments.tsv" "$n" > "$c/order.txt.part" && mv "$c/order.txt.part" "$c/order.txt"
  fi
  all=$(head -n "$count" "$c/order.txt")
  total=$(echo $all | wc -w | tr -d ' ')
  i=0
  while [ "$i" -lt "$total" ]; do
    ids=$(echo $all | tr ' ' '\n' | sed -n "$((i + 1)),$((i + 15))p")
    for kind in ${EXPAND_KINDS:-sparse dense}; do
      out=${name}_$kind
      todo=0
      for s in $ids; do [ -e "$c/$out/$s.json" ] || todo=$((todo + 1)); done
      [ "$todo" -gt 0 ] || continue
      [ "$(left)" -gt 60 ] || { echo "$qn controls: deadline reached at window $((i + 1)), $kind"; exit 0; }
      for p in 1 2 3; do
        /usr/bin/python3 -I "$here/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 --start cdsctl \
          --budget "$(left)" --out "cdsctl/$out" "$q" "$c/$out.fa" "$tax" $ids \
          > /dev/null 2>> "$c/$out.log" &
      done
      wait
      todo=0
      for s in $ids; do [ -e "$c/$out/$s.json" ] || todo=$((todo + 1)); done
      [ "$todo" -eq 0 ] || { echo "$qn controls: $kind batch at window $((i + 1)), $todo left"; exit 0; }
    done
    i=$((i + 15))
  done
  echo "$qn controls: $total windows expanded (${EXPAND_KINDS:-sparse dense})"
done
echo "$name controls: done"
