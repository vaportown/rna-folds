#!/bin/sh
# Does a lead's core resemble anything else in its own genome (an rRNA site that an
# r-protein leader could mimic, a repeat)? blastn-short, both strands, E <= 10;
# each hit is placed in or out of a Prodigal CDS.
# Usage: genome_check.sh <data dir> <acc> <contig> <core from-to> <segment from-to> <out dir>
set -e
d=$1; acc=$2; contig=$3; core=$4; seg=$5; out=$6; mkdir -p "$out"
gzip -dc "$d/genomes/$acc.fna.gz" > "$out/genome.fna"
/usr/bin/python3 -I - "$out" "$contig" "$core" "$seg" <<'PY'
import sys
out, contig, core, seg = sys.argv[1:5]
seq, cur = {}, None
for ln in open(f"{out}/genome.fna"):
    if ln.startswith(">"):
        cur = ln[1:].split()[0]; seq[cur] = []
    else:
        seq[cur].append(ln.strip())
g = "".join(seq[contig]).upper()
with open(f"{out}/query.fa", "w") as fh:
    for tag, r in (("core", core), ("segment", seg)):
        a, b = (int(x) for x in r.split("-"))
        fh.write(f">{tag}_{a}-{b}\n{g[a-1:b]}\n")
PY
"${RNA_FOLDS_BIN:+$RNA_FOLDS_BIN/}blastn" -query "$out/query.fa" -subject "$out/genome.fna" -task blastn-short -word_size 7 -evalue 10 -strand both -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore" > "$out/vs_genome.tsv"
gzip -dc "$d/genomes/$acc.gff.gz" | awk -F'\t' '$3=="CDS"{print $1"\t"$4"\t"$5"\t"$7}' > "$out/cds.tsv"
/usr/bin/python3 -I - "$out" <<'PY'
import sys
out = sys.argv[1]
cds = {}
for ln in open(f"{out}/cds.tsv"):
    c, a, b, s = ln.rstrip("\n").split("\t")
    cds.setdefault(c, []).append((int(a), int(b), s))
rows = [ln.rstrip("\n").split("\t") for ln in open(f"{out}/vs_genome.tsv")]
rows.sort(key=lambda r: float(r[8]))
print("query            len  ident  genome pos             E      where")
for r in rows[:15]:
    c, a, b = r[1], int(r[6]), int(r[7])
    lo, hi = min(a, b), max(a, b)
    where = [f"CDS {x}-{y} {s}" for x, y, s in cds.get(c, []) if x <= hi and y >= lo]
    print(f"{r[0]:<16} {r[3]:>3} {float(r[2]):5.1f}%  {c}:{lo}-{hi}  {float(r[8]):8.2g}  {', '.join(where) or 'outside CDS'}")
PY
rm -f "$out/genome.fna"
