#!/bin/sh
# Usage: dense_stage.sh <deadline epoch> <name> <group> <add.tsv> <query dir>...
# A class-dense second look at some of one group's queries. The group's
# database (data/yield/igrdb/<group>.fa) holds a stratified sample of each
# query's class, a few percent of a large class, so a motif confined to the
# class has few homologs. Here the group's genomes plus the genomes in
# <add.tsv> (dense_pick.py: more GTDB representatives of the class, up to N per
# genus) make data/work/dense/<name>.fa, and every segment that the group's run
# expanded for each query is expanded again against it with the same settings
# (--out dense_<name>, the same -Z), so the two runs compare segment by segment.
# Segments whose group run found 1 or 2 significant pairs go first, the ones a
# denser database could lift to L3, then those with 3 or more (known RNAs and
# repeats, which should stay where they are), then the rest, each in list order.
# Steps resume: gene calls for the added genomes (prodigal_all.sh, 3 jobs), the
# database once every added genome has them, then the expansions, three
# expand.py processes per query sharing the list; no segment starts within six
# minutes of the deadline.
set -u
end=$1; name=$2; group=$3; add=$4; shift 4
here=$(cd "$(dirname "$0")" && pwd)
E=${RNA_FOLDS_TOOLS:-$(t=$(command -v cmsearch) && dirname "$t")}
left() { echo $(( end - $(date +%s) - 360 )); }
root=$(cd "$(dirname "$1")" && pwd); data=$(dirname "$root"); G=$data/genomes
dd=$data/work/dense
db=$dd/$name.fa
mkdir -p "$dd"
lacking() {  # added genomes without <acc>.$1 in the store
  tail -n +2 "$add" | cut -f1 | while read -r a; do [ -e "$G/$a.$1" ] || echo "$a"; done |
    wc -l | tr -d ' '
}
if [ ! -s "$db.ssi" ]; then
  n=$(lacking fna.gz)
  [ "$n" -eq 0 ] || { echo "$name: $n added genomes not fetched yet"; exit 0; }
  if [ "$(lacking gff.gz)" -gt 0 ]; then
    sh "$here/prodigal_all.sh" "$G" 3 "$(left)" "$add" | tail -1
    n=$(lacking gff.gz)
    [ "$n" -eq 0 ] || { echo "$name: $n added genomes without gene calls"; exit 0; }
  fi
  [ "$(left)" -gt 300 ] || { echo "$name: deadline reached before the database"; exit 0; }
  { cat "$root/igrdb/$group.fa.list"; tail -n +2 "$add" | cut -f1; } | sort -u > "$db.list"
  /usr/bin/python3 -I "$here/igr_db.py" "$G" "$db" --list "$db.list" 2>&1 | tail -1
  "$E/esl-sfetch" --index "$db" > /dev/null && echo "$name: database indexed"
fi
[ -s "$db.ssi" ] || { echo "$name: no database"; exit 1; }
tax=$dd/$name.tax.tsv
if [ ! -s "$tax" ]; then
  { cat "$root/tax.tsv"; tail -n +2 "$add" | cut -f1,7; } | sort -u > "$tax.part" && mv "$tax.part" "$tax"
fi
for q in "$@"; do
  qn=$(basename "$q")
  [ "$(left)" -gt 60 ] || { echo "deadline reached at $qn"; exit 0; }
  # the segments the group's run expanded: 1-2 significant pairs, then 3+, then 0
  ids=$(/usr/bin/python3 -I - "$q" "exp_$group" <<'PY'
import json, os, sys
q, exp = sys.argv[1:3]
rank = []
with open(os.path.join(q, "tier2.txt"), encoding="ascii") as fh:
    order = fh.read().split()
for i, s in enumerate(order):
    p = os.path.join(q, exp, s + ".json")
    if not os.path.exists(p):
        continue
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    r = (d.get("rounds") or [{}])[-1]
    n = max(r.get("sig_all") or 0, (d.get("fold") or {}).get("sig_bp") or 0)
    rank.append((0 if n in (1, 2) else 1 if n >= 3 else 2, i, s))
print("\n".join(s for _, _, s in sorted(rank)))
PY
)
  [ -n "$ids" ] || continue
  total=$(echo "$ids" | wc -l | tr -d ' ')
  todo=0
  for s in $ids; do [ -e "$q/dense_$name/$s.json" ] || todo=$((todo + 1)); done
  if [ "$todo" -gt 0 ]; then
    for i in 1 2 3; do
      /usr/bin/python3 -I "$here/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 \
        --budget "$(left)" --out "dense_$name" "$q" "$db" "$tax" $ids \
        > /dev/null 2>> "$q/dense_$name.log" &
    done
    wait
    todo=0
    for s in $ids; do [ -e "$q/dense_$name/$s.json" ] || todo=$((todo + 1)); done
  fi
  echo "$qn: $((total - todo)) of $total segments expanded again"
  [ "$todo" -eq 0 ] || exit 0
done
echo "$name: expansions done"
