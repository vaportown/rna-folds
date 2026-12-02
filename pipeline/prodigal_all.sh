#!/bin/sh
# Usage: prodigal_all.sh <genome store> <jobs> <budget seconds> [accession list...]
# Runs Prodigal (single-genome mode, table 11) on each genome in the accession
# lists (first column; every genome in the store when no list is given) that
# has <acc>.fna.gz but no <acc>.gff.gz yet, and gzips the GFF. No new genome
# is started after the budget, so a run ends cleanly and the next run resumes.
# A genome whose GFF appeared after the list was made (another run working the
# same list in another order) is skipped.
# Prodigal reads an uncompressed copy rather than stdin, because on stdin it
# leaves tmp.prodigal.stdin.<pid> in the working directory when killed.
set -eu
store=$1; jobs=$2; budget=$3; shift 3
deadline=$(( $(date +%s) + budget ))
{
  if [ "$#" -gt 0 ]; then
    for l in "$@"; do cut -f1 "$l" | grep -v '^accession$'; done
  else
    ls "$store" | sed -n 's/\.fna\.gz$//p'
  fi
} | awk '!seen[$0]++' | while read -r a; do
  [ -e "$store/$a.fna.gz" ] && [ ! -e "$store/$a.gff.gz" ] && printf '%s\n' "$a"
done | xargs -P "$jobs" -I{} sh -c '
  s=$1; a=$2; deadline=$3
  [ "$(date +%s)" -lt "$deadline" ] || exit 0
  [ -e "$s/$a.gff.gz" ] && exit 0
  part="$s/$a.gff.part.$$"
  fna="$s/$a.fna.part.$$"
  gzip -dc "$s/$a.fna.gz" > "$fna" && prodigal -f gff -q -i "$fna" -o "$part" &&
  gzip -f "$part" && mv "$part.gz" "$s/$a.gff.gz"
  rm -f "$fna"
' sh "$store" {} "$deadline"
printf 'gff files: %s of %s genomes\n' \
  "$(ls "$store" | grep -c '\.gff\.gz$')" "$(ls "$store" | grep -c '\.fna\.gz$')"
