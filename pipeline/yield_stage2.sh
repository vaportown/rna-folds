#!/bin/sh
# Usage: yield_stage2.sh <deadline epoch> <group> <query dir>...
# Homolog expansion for the yield-run queries of one group (a phylum, or
# several small ones) against the group's IGR database, then gene context of
# the expanded hits. The database is data/yield/igrdb/<group>.fa: the IGRs of
# the group's queries and all their neighbours, built (with an esl-sfetch index)
# once every one of those genomes has gene calls.
#
# Each query's segments are ranked by tier2.py (breadth of BLAST homologs) and
# expanded in waves across the group: ranks 1-60 of every query, then 61-100,
# then 101-200, so a budget cut leaves every query with its best segments done.
# Once per query, before its next expansion, segments not yet expanded that
# already hit an Rfam family move to the end of the list (rfam_pre.py, marker
# <query dir>/rfam_pre.done; the original ranking is kept in tier2.rank.txt).
# Three expand.py processes (one thread each) share each list through lock
# files; --gate 2 stops a segment whose first round finds fewer than 2 genera;
# -Z is fixed at the recall database's search space (353.2 Mb), so E-value
# thresholds match the recall runs. Gene context (exp_context.py) is redone for
# a query after each wave (marker <query dir>/exp_<group>.ctx<first rank>.done).
#
# After each query's wave, the query's scans run (once per query and wave):
# every segment with a significant pair against full Rfam (rfam_full.py,
# marker <query dir>/rfam_full.<first rank>.done); the homologs of every
# segment at L3 for tRNA and tmRNA genes (trna_check.py, marker
# <query dir>/trna2.<first rank>.done, named for the second search settings,
# so queries checked with the first are checked again); the same segments'
# second-look checks
# (triage.py: RNAcode, guide-RNA boxes, neighbouring rRNA, mobile-element and
# annotated genes; <query dir>/exp_<group>.triage.tsv, marker
# <query dir>/triage.<first rank>.done).
#
# After each wave that is finished for every query whose stage 1 is done, the
# group's tables are written for those queries: the candidate table
# (candidates.py, data/yield/candidates_<group>.tsv) and the novelty check of
# its candidates against published motifs and Rfam's HMMs (novelty.py with
# work/novelty/refs_rfam.hmm, data/yield/novelty_<group>.tsv). Each wave's
# tables replace the previous ones. The first two waves' tables are interim and
# made once (marker data/yield/tables_<group>.<first rank>.done); the last
# wave's are made again whenever more queries have finished stage 1.
# Everything resumes, and no segment starts within six minutes of the deadline.
set -u
end=$1; group=$2; shift 2
here=$(cd "$(dirname "$0")" && pwd)
E=${RNA_FOLDS_TOOLS:-$(t=$(command -v cmsearch) && dirname "$t")}
left() { echo $(( end - $(date +%s) - 360 )); }
# WAVES limits the run to some waves (2026-11-30, depth over breadth: "1-60");
# the last wave listed gets the tables remade as more queries finish it
waves=${WAVES:-1-60 61-100 101-200}
lastlo=${waves##* }; lastlo=${lastlo%-*}
root=$(cd "$(dirname "$1")" && pwd); data=$(dirname "$root"); G=$data/genomes
mkdir -p "$root/igrdb"
db=$root/igrdb/$group.fa
if [ ! -s "$db.ssi" ]; then
  for q in "$@"; do cat "$q/chrom.txt"; tail -n +2 "$q/neighbors.tsv" | cut -f1; done | sort -u > "$db.list"
  nogff=0
  while read -r a; do [ -e "$G/$a.gff.gz" ] || nogff=$((nogff + 1)); done < "$db.list"
  [ "$nogff" -eq 0 ] || { echo "$group: $nogff genomes without gene calls yet"; exit 0; }
  /usr/bin/python3 -I "$here/igr_db.py" "$G" "$db" --list "$db.list" 2>&1 | tail -1
  "$E/esl-sfetch" --index "$db" > /dev/null && echo "$group: database indexed"
fi
[ -s "$db.ssi" ] || { echo "$group: no database"; exit 1; }
# accession -> GTDB taxonomy for every yield genome (expand.py counts genera with it)
if [ ! -s "$root/tax.tsv" ]; then
  { for n in "$root"/*/neighbors.tsv; do tail -n +2 "$n" | cut -f1,7; done
    tail -n +2 "$root/queries.tsv" | cut -f2,3; } | sort -u > "$root/tax.tsv.part" &&
    mv "$root/tax.tsv.part" "$root/tax.tsv"
fi

# post <query dir> <first rank>: the per-query scans of a finished wave, each
# once per query and wave: full Rfam, the tRNA and tmRNA genes under the
# homologs, the second-look checks; returns 1 when the deadline is too close
# or a scan fails or is cut short
post() {
  q=$1; lo=$2
  if [ ! -e "$q/rfam_full.$lo.done" ]; then
    [ "$(left)" -gt 300 ] || { echo "deadline reached before the Rfam scan of $(basename "$q")"; return 1; }
    /usr/bin/python3 -I "$here/rfam_full.py" "$q" "$data/ref/rfam-15.1" --exp "exp_$group" --cpu 3 \
      2>> "$q/exp_$group.log" || { echo "Rfam scan of $(basename "$q") failed"; return 1; }
    touch "$q/rfam_full.$lo.done"
  fi
  if [ ! -e "$q/trna2.$lo.done" ]; then
    [ "$(left)" -gt 300 ] || { echo "deadline reached before the tRNA check of $(basename "$q")"; return 1; }
    # exit 3: budget reached with segments left, or another check holds the
    # query; the tables wait for the next chunk rather than use a partial check
    /usr/bin/python3 -I "$here/trna_check.py" "$q" "exp_$group" "$db" "$data/ref/rfam-15.1/Rfam.cm" \
      --cpu 3 --budget "$(( $(left) - 240 ))" 2>> "$q/exp_$group.log" ||
      { echo "tRNA check of $(basename "$q") not finished"; return 1; }
    touch "$q/trna2.$lo.done"
  fi
  if [ ! -e "$q/triage.$lo.done" ]; then
    [ "$(left)" -gt 300 ] || { echo "deadline reached before the triage of $(basename "$q")"; return 1; }
    /usr/bin/python3 -I "$here/triage.py" "$q" "exp_$group" "$q/exp_$group.triage.tsv" \
      --budget "$(( $(left) - 240 ))" 2>> "$q/exp_$group.log" ||
      { echo "triage of $(basename "$q") not finished"; return 1; }
    touch "$q/triage.$lo.done"
  fi
}

# tables <wave> <query dir>...: the per-query scans (normally done already), the
# candidate table and the novelty check over these queries' expansions so far;
# returns 1 when the deadline is too close to finish
tables() {
  w=$1; shift
  lo=${w%-*}
  mark=$root/tables_$group.$lo.done
  if [ -e "$mark" ]; then
    [ "$lo" = "$lastlo" ] || return 0
    [ "$(cat "$mark")" = "$*" ] && return 0
  fi
  for q in "$@"; do post "$q" "$lo" || return 1; done
  [ "$(left)" -gt 900 ] || { echo "deadline reached before the wave $w tables"; return 1; }
  /usr/bin/python3 -I "$here/candidates.py" "$root" "$root/candidates_$group.tsv" "$@" \
    --exp "exp_$group" || return 1
  refs=$data/work/novelty/refs_rfam.hmm
  if [ -s "$refs" ]; then
    /usr/bin/python3 -I "$here/novelty.py" "$root/novelty_$group.tsv" "$refs" "$root" \
      "$root/candidates_$group.tsv" --exp "exp_$group" --cpu 3 2>&1 | tail -1
  fi
  echo "$*" > "$mark.part" && mv "$mark.part" "$mark"
  echo "$group: tables after wave $w for $# queries"
}

for wave in $waves; do
  lo=${wave%-*}; hi=${wave#*-}
  ready=""
  for q in "$@"; do
    name=$(basename "$q")
    [ "$(left)" -gt 60 ] || { echo "deadline reached at wave $wave, $name"; exit 0; }
    if [ ! -e "$q/context.done" ]; then
      [ "$lo" = 1 ] && echo "$name: stage 1 not done"
      continue
    fi
    ready="$ready $q"
    [ -s "$q/tier2.txt" ] || /usr/bin/python3 -I "$here/tier2.py" "$q" > "$q/tier2.txt" 2> /dev/null
    # once per query: segments that Rfam already explains move to the end of
    # the list, so the waves spend their expansions on unknown ones
    if [ ! -e "$q/rfam_pre.done" ] && [ -s "$q/tier2.txt" ] && [ "$(left)" -gt 300 ]; then
      /usr/bin/python3 -I "$here/rfam_pre.py" "$q" "$data/ref/rfam-15.1" --exp "exp_$group" --cpu 3 \
        2>> "$q/exp_$group.log" && touch "$q/rfam_pre.done"
    fi
    ids=$(sed -n "${lo},${hi}p" "$q/tier2.txt")
    [ -n "$ids" ] || continue
    todo=0
    for s in $ids; do [ -e "$q/exp_$group/$s.json" ] || todo=$((todo + 1)); done
    if [ "$todo" -gt 0 ]; then
      for i in 1 2 3; do
        /usr/bin/python3 -I "$here/expand.py" --rounds 2 --gate 2 --cpu 1 --Z 353.2 \
          --budget "$(left)" --out "exp_$group" "$q" "$db" "$root/tax.tsv" $ids \
          > /dev/null 2>> "$q/exp_$group.log" &
      done
      wait
      todo=0
      for s in $ids; do [ -e "$q/exp_$group/$s.json" ] || todo=$((todo + 1)); done
      if [ "$todo" -gt 0 ]; then
        echo "$name: wave $wave, $todo segments left"
        exit 0
      fi
    fi
    if [ ! -e "$q/exp_$group.ctx$lo.done" ]; then
      [ "$(left)" -gt 60 ] || { echo "deadline reached before the gene context of $name"; exit 0; }
      acc=$(cat "$q/chrom.txt")
      /usr/bin/python3 -I "$here/exp_context.py" "$q" "exp_$group" "$G" \
        --annot "$root/annot/$acc.genes.tsv" --tax "$root/tax.tsv" --threads 3 \
        > /dev/null 2>> "$q/exp_$group.log" && touch "$q/exp_$group.ctx$lo.done"
      echo "$name: wave $wave done ($(ls "$q/exp_$group" | grep -c '\.json$') segments expanded)"
    fi
    # the query's scans run now rather than when the whole group has finished
    # the wave, so its candidates can be looked at early; scans that do not
    # finish (deadline, error) leave the next queries to expand, and tables()
    # tries them again before it writes anything
    [ -e "$q/exp_$group.ctx$lo.done" ] && post "$q" "$lo"
  done
  [ -n "$ready" ] || { echo "$group: no query has finished stage 1"; exit 0; }
  tables "$wave" $ready || exit 0
done
n=$(echo $ready | wc -w | tr -d ' ')
if [ "$n" -eq "$#" ]; then
  echo "$group: all waves done"
else
  echo "$group: waves done for $n of $# queries; run again once stage 1 has finished the rest"
fi
