#!/bin/sh
# Usage: coding_prereg.sh <deadline epoch> <freeze|test> <name> <group> <add.tsv> <query dir> [count]
# The held-out test's negative controls (prereg/README.md, "False-support
# rate"): coding windows frozen and tested exactly as the leads were.
#   freeze: dense_controls.sh with EXPAND_KINDS=sparse expands the first
#           <count> (default 60) windows of the query's fixed random order
#           against the class's genomes in the group database, then
#           prereg.py --coding freezes each window's CaCoFold structure into
#           ../prereg/controls/coding_<qn>_<name>/. Commit that before testing.
#   test:   prereg_test.py on each frozen window, with the dense gene-family
#           database (the class's genomes plus <add.tsv>) as the candidates,
#           into work/heldout_coding/; results in work/heldout_coding/results.tsv.
# Run from data/. Every step resumes; nothing starts within six minutes of the deadline.
set -u
end=$1; step=$2; name=$3; group=$4; add=$5; q=$6; count=${7:-60}
here=$(cd "$(dirname "$0")" && pwd)
left() { echo $(( end - $(date +%s) - 360 )); }
qn=$(basename "$q"); qn=${qn%%-*}
c=$q/cdsctl
P=../prereg/controls/coding_${qn}_$name
case $step in
freeze)
  EXPAND_KINDS=sparse sh "$here/dense_controls.sh" "$end" "$name" "$group" "$add" "$count" "$q" || exit $?
  [ -s "$c/order.txt" ] || exit 0
  ids=$(head -n "$count" "$c/order.txt")
  todo=0
  for s in $ids; do [ -e "$c/${name}_sparse/$s.json" ] || todo=$((todo + 1)); done
  [ "$todo" -eq 0 ] || { echo "$qn coding freeze: $todo windows not expanded yet"; exit 0; }
  [ -s "$P/leads.tsv" ] && { echo "$qn coding freeze: already frozen in $P"; exit 0; }
  dirs=$(for s in $ids; do echo "$c/${name}_sparse/$s"; done)
  /usr/bin/python3 -I "$here/prereg.py" --coding "$P" $dirs > "$P.log.part" 2>&1
  rc=$?; mkdir -p "$P"; mv "$P.log.part" "$P/freeze.log"
  echo "$qn coding freeze: $(tail -n +2 "$P/leads.tsv" 2>/dev/null | wc -l | tr -d ' ') of $count windows frozen (exit $rc)"
  ;;
test)
  [ -s "$P/leads.tsv" ] || { echo "$qn coding test: nothing frozen in $P"; exit 1; }
  git -C "$here/.." ls-files --error-unmatch "prereg/controls/coding_${qn}_$name/leads.tsv" > /dev/null 2>&1 ||
    { echo "$qn coding test: $P is not committed; commit the freeze first"; exit 1; }
  W=work/heldout_coding
  mkdir -p "$W"
  n=0
  for t in $(tail -n +2 "$P/leads.tsv" | cut -f1); do
    [ -e "$W/$t/dense/done" ] && continue
    [ "$(left)" -gt 0 ] || { echo "$qn coding test: deadline reached after $n windows"; exit 0; }
    /usr/bin/python3 -I "$here/prereg_test.py" "$P" "$t" "$W" "$c/${name}_dense.fa" --label dense > /dev/null 2>> "$W/test.log" &&
      touch "$W/$t/dense/done"
    n=$((n + 1))
  done
  echo "$qn coding test: $(ls -d $W/${qn}_*/dense/done 2>/dev/null | wc -l | tr -d ' ') of $(tail -n +2 "$P/leads.tsv" | wc -l | tr -d ' ') frozen windows tested"
  ;;
*) echo "step must be freeze or test"; exit 2 ;;
esac
