#!/bin/sh
# Does y01's core resemble any rRNA of its own genome (an r-protein site mimic would)?
# Usage: check.sh <repo data dir> <out dir>
set -e
d=$1; out=$2; mkdir -p "$out"
g=$d/genomes/GCF_039993895.1.fna.gz; gff=$d/genomes/GCF_039993895.1.gff.gz
gzip -dc "$g" > "$out/genome.fna"
/usr/bin/python3 -I - "$out" <<'PY'
import sys
out=sys.argv[1]
seq,cur={},None
for ln in open(f"{out}/genome.fna"):
    if ln.startswith(">"): cur=ln[1:].split()[0]; seq[cur]=[]
    else: seq[cur].append(ln.strip())
seq={k:"".join(v).upper() for k,v in seq.items()}
core=seq["NZ_CP121194.1"][2623449-1:2623503]
seg=seq["NZ_CP121194.1"][2623386-1:2623550]
open(f"{out}/y01.fa","w").write(f">y01_core_2623449-2623503\n{core}\n>y01_segment_2623386-2623550\n{seg}\n")
PY
# The annotation is Prodigal's (CDS only), so instead of finding the rRNA genes
# the whole genome, rRNA operons included, is searched.
"${RNA_FOLDS_BIN:+$RNA_FOLDS_BIN/}blastn" -query "$out/y01.fa" -subject "$out/genome.fna" -task blastn-short -word_size 7 -evalue 10 -strand both -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore" > "$out/vs_genome.tsv"
echo "hits to the genome (E <= 10):"; sort -k9,9g "$out/vs_genome.tsv" | head -n 10
rm -f "$out/genome.fna"
