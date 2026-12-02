#!/bin/sh
# Usage: recall_controls.sh <deadline epoch> <out name> <query dir> [count]
# Coding-window negative controls for one recall genome (cds_controls.py made
# <query dir>/cdsctl): the windows' gene families (cds_family.py family against
# data/work/proteome/t536.faa), then the homolog expansion of the first <count>
# windows (default 60) of <query dir>/cdsctl/order.txt into
# <query dir>/cdsctl/<out name>, with the settings of the real segments
# (expand.py --rounds 2 --gate 2 --Z 353.2, three processes of one thread).
# order.txt is a fixed random order of the windows with BLAST homologs
# (cdsctl/segments.tsv), written once with the genome's number in the 2024
# paper as the seed. Everything resumes; no window starts within six minutes of
# the deadline.
set -u
end=$1; name=$2; q=$3; count=${4:-60}
here=$(cd "$(dirname "$0")" && pwd)
data=$(cd "$here/../data" && pwd)
left() { echo $(( end - $(date +%s) - 360 )); }
c=$q/cdsctl
b=$(basename "$q"); n=${b%%-*}
if [ ! -s "$c/family.fa.ssi" ]; then
  [ "$(left)" -gt 300 ] || { echo "$b controls: deadline reached before the gene families"; exit 0; }
  /usr/bin/python3 -I "$here/cds_family.py" family "$q" "$data/genomes" "$data/work/proteome/t536.faa" \
    --threads 3 2>&1 | tail -1
fi
[ -s "$c/family.fa.ssi" ] || { echo "$b controls: no gene families"; exit 1; }
if [ ! -s "$c/order.txt" ]; then
  /usr/bin/python3 -I -c '
import csv, random, sys
ids = sorted(r["segment"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"))
random.Random(int(sys.argv[2])).shuffle(ids)
print("\n".join(ids))' "$c/segments.tsv" "$n" > "$c/order.txt.part" && mv "$c/order.txt.part" "$c/order.txt"
fi
ids=$(head -n "$count" "$c/order.txt")
total=$(echo $ids | wc -w | tr -d ' ')
todo=0
for s in $ids; do [ -e "$c/$name/$s.json" ] || todo=$((todo + 1)); done
if [ "$todo" -gt 0 ]; then
  [ "$(left)" -gt 60 ] || { echo "$b controls: deadline reached, $todo of $total left"; exit 0; }
  for i in 1 2 3; do
    /usr/bin/python3 -I "$here/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 --start cdsctl \
      --budget "$(left)" --out "cdsctl/$name" "$q" "$c/family.fa" "$data/work/tax.tsv" $ids \
      > /dev/null 2>> "$c/$name.log" &
  done
  wait
  todo=0
  for s in $ids; do [ -e "$c/$name/$s.json" ] || todo=$((todo + 1)); done
fi
echo "$b controls: $((total - todo)) of $total expanded"
