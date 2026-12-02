#!/bin/sh
# run_dar2016.sh: maps the Term-seq reads of Dar, Prasse, Schmitz & Sorek
# (2016, Nature Microbiology 1:16143; ENA PRJEB14292) for Sulfolobus
# acidocaldarius DSM 639 (ERR1447919-21, libraries s_acido_1-3, paired) to
# NC_007181.1, to see where RNAs end around the q00303 hairpin
# (NC_007181.1:755,444-755,530, + strand, just after Saci_0943). Read 1 of a
# Term-seq pair starts at an RNA's 3' end, as the reverse complement.
#
# Ran on another machine (Linux x86_64) at nice 10 with 4 bowtie2 threads,
# 2026-12-01. Steps: env (pinned
# bowtie2 and samtools from bioconda), ref (the genome the project's database
# used, indexed), raw (the six fastq.gz files, md5-checked against ENA's
# record), map (bowtie2 --local on pairs, sorted BAM per library). Everything
# resumes; never run two at once. Progress lines go to dar2016/logs/run.log;
# the run ends by writing one line to dar2016/logs/run.end: "done" or
# "failed: ...".
set -u
R=${RNA_FOLDS_ROOT:-$(pwd)}
W=$R/dar2016
L=$W/logs
M=$R/env-map
UA="research-client/1.0"
mkdir -p "$W/raw" "$W/ref" "$W/map" "$L"
rm -f "$L/run.end"
say() { echo "$(date -u +%FT%TZ) $*" >> "$L/run.log"; }
fail() { say "failed: $*"; echo "failed: $*" > "$L/run.end"; exit 1; }
say "start"

if [ ! -x "$M/bin/bowtie2" ] || [ ! -x "$M/bin/samtools" ]; then
  say "env: creating $M"
  ${MAMBA:-mamba} create -y -p "$M" -c conda-forge -c bioconda --override-channels \
    bowtie2=2.5.4 samtools=1.21 > "$L/env.out" 2>&1 || fail "env (see logs/env.out)"
fi
say "env: $("$M/bin/bowtie2" --version 2>/dev/null | head -1 | sed 's/.*version/bowtie2/'); $("$M/bin/samtools" --version | head -1)"

if [ ! -s "$W/ref/saci.1.bt2" ]; then
  gzip -dc "$R/data/genomes/GCF_000012285.1.fna.gz" > "$W/ref/saci.fna" || fail "ref unzip"
  n=$(grep -c '^>' "$W/ref/saci.fna"); h=$(head -1 "$W/ref/saci.fna" | cut -d' ' -f1)
  [ "$n" = 1 ] && [ "$h" = ">NC_007181.1" ] || fail "ref: $n records, first $h"
  "$M/bin/bowtie2-build" --threads 4 "$W/ref/saci.fna" "$W/ref/saci" > "$L/build.out" 2>&1 || fail "bowtie2-build"
  "$M/bin/samtools" faidx "$W/ref/saci.fna" || fail "faidx"
  say "ref: indexed $(cut -f1,2 "$W/ref/saci.fna.fai" | tr '\t' ' ')"
fi

while IFS="$(printf '\t')" read -r run lib u1 m1 u2 m2; do
  for k in 1 2; do
    f="$W/raw/${run}_$k.fastq.gz"
    if [ $k = 1 ]; then u=$u1; md=$m1; else u=$u2; md=$m2; fi
    [ -e "$f.ok" ] && continue
    say "raw: $run R$k"
    # ENA's server sometimes closes a transfer early (curl exit 18, seen
    # 2026-12-01), which curl's --retry does not cover. Each new attempt
    # resumes from the bytes already on disk (-C -); the md5 below checks the
    # joined file.
    i=0
    until curl -sS -A "$UA" --retry 5 --retry-delay 20 -C - -o "$f.part" "$u" 2>> "$L/curl.err" < /dev/null; do
      i=$((i + 1))
      [ "$(md5sum "$f.part" 2>/dev/null | cut -d' ' -f1)" = "$md" ] && break
      [ "$i" -ge 12 ] && fail "download $run R$k: $i attempts ended early (logs/curl.err)"
      say "raw: $run R$k attempt $i ended early at $(stat -c %s "$f.part" 2>/dev/null) bytes; resuming"
      sleep 15
    done
    got=$(md5sum "$f.part" | cut -d' ' -f1)
    [ "$got" = "$md" ] || { rm -f "$f.part"; fail "md5 $run R$k: got $got, ENA says $md"; }
    mv "$f.part" "$f" && echo "$md" > "$f.ok"
  done
done < "$W/runs.tsv"
say "raw: all six files match ENA's md5"

while IFS="$(printf '\t')" read -r run lib u1 m1 u2 m2; do
  b="$W/map/$lib.bam"
  [ -s "$b.bai" ] && continue
  say "map: $lib"
  "$M/bin/bowtie2" --local -p 4 -X 1000 --soft-clipped-unmapped-tlen -x "$W/ref/saci" \
    -1 "$W/raw/${run}_1.fastq.gz" -2 "$W/raw/${run}_2.fastq.gz" 2> "$L/map_$lib.out" < /dev/null \
    | "$M/bin/samtools" sort -@ 2 -m 768M -O bam -T "$W/map/$lib.tmp" -o "$b.part" - || fail "map $lib"
  grep -q "overall alignment rate" "$L/map_$lib.out" || fail "map $lib: bowtie2 did not finish (logs/map_$lib.out)"
  mv "$b.part" "$b" && "$M/bin/samtools" index "$b" || fail "index $lib"
  say "map: $lib $(tail -1 "$L/map_$lib.out")"
done < "$W/runs.tsv"

say "done"
echo "done" > "$L/run.end"
