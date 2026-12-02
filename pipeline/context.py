#!/usr/bin/env python3
"""Gene context of conserved segments: what gene does each homolog sit in front of?

Usage: context.py <query dir> <genome store> <annot genes.tsv> [--max-gap 500]
                  [--threads 2] [segment ids...]

For each oriented segment (all of segments.tsv, or the ids given), every
sequence in seg/<id>.fa names its contig and span in reading orientation
(contig/lo-hi on +, contig/hi-lo on -). The downstream gene is the first
Prodigal CDS on the same strand that starts within --max-gap nt after the
span's end. Its protein (translation table 11) goes into one FASTA for the
query; MMseqs2 clusters them (30% identity, 50% coverage).

Writes <query dir>/context.tsv: segment, the query's downstream gene (distance,
RefSeq locus tag and product from <annot genes.tsv>), how many sequences have a
downstream gene, and how many of those fall in the query gene's cluster
(same_family), plus the most common cluster and its count when the query has
no downstream gene or a different one.
"""
import bisect
import csv
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
MMSEQS = shutil.which("mmseqs") or os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mmseqs")


def translate(nt):
    prot = "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))
    if prot:
        prot = "M" + prot[1:]          # alternative start codons read as Met
    return prot.rstrip("*")


def parse_name(name):
    contig, span = name.rsplit("/", 1)
    a, b = (int(x) for x in span.split("-"))
    return contig, a, b               # a > b means the minus strand


class GeneIndex:
    """Prodigal CDS of one contig, searchable by start codon position."""

    def __init__(self, genes):
        self.plus = sorted((s, e) for s, e, st in genes if st == "+")
        self.plus_s = [g[0] for g in self.plus]
        self.minus = sorted((e, s) for s, e, st in genes if st == "-")
        self.minus_e = [g[0] for g in self.minus]

    def downstream(self, a, b, max_gap):
        """First CDS on the strand of span (a, b) whose start codon lies in
        [-40, max_gap] nt past the span's end; returns (gene, distance)."""
        if a <= b:
            i = bisect.bisect_left(self.plus_s, b - 40)
            if i < len(self.plus) and self.plus[i][0] <= b + max_gap:
                s, e = self.plus[i]
                return (s, e, "+"), s - b
            return None, None
        i = bisect.bisect_right(self.minus_e, b + 40) - 1
        if i >= 0 and self.minus[i][0] >= b - max_gap:
            e, s = self.minus[i]
            return (s, e, "-"), b - e
        return None, None


def main():
    argv = sys.argv[1:]
    opts = {"--max-gap": 500, "--threads": 2}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = int(argv.pop(0))
        else:
            pos.append(x)
    qdir, store, annot = pos[:3]
    wanted = pos[3:]
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    contig_asm = {r["contig"]: r["assembly"] for r in csv.DictReader(
        open(os.path.join(qdir, "db", "contigs.tsv"), encoding="utf-8"), delimiter="\t")}
    segs = list(csv.DictReader(open(os.path.join(qdir, "segments.tsv"), encoding="utf-8"),
                               delimiter="\t"))
    if wanted:
        segs = [s for s in segs if s["segment"] in set(wanted)]
    refseq = list(csv.DictReader(open(annot, encoding="utf-8"), delimiter="\t"))

    # every sequence of every segment, grouped by genome
    by_asm = defaultdict(list)       # asm -> [(segment, idx, contig, a, b)]
    members = {}
    for s in segs:
        names = [ln[1:].strip() for ln in open(os.path.join(qdir, "seg", s["segment"] + ".fa"),
                                               encoding="ascii") if ln.startswith(">")]
        members[s["segment"]] = names
        for i, n in enumerate(names):
            contig, a, b = parse_name(n)
            asm = chrom if i == 0 else contig_asm.get(contig)
            if asm:
                by_asm[asm].append((s["segment"], i, contig, a, b))

    prot = {}                         # (segment, idx) -> (protein id, distance)
    faa_path = os.path.join(qdir, "context.faa")
    with open(faa_path, "w", encoding="ascii") as faa:
        for asm, reqs in by_asm.items():
            gff = os.path.join(store, asm + ".gff.gz")
            fna = os.path.join(store, asm + ".fna.gz")
            if not (os.path.exists(gff) and os.path.exists(fna)):
                continue
            cds = genome_io.read_cds(gff)
            index = {c: GeneIndex(g) for c, g in cds.items()}
            seqs = genome_io.read_fasta(fna)
            written = set()
            for seg, i, contig, a, b in reqs:
                if contig not in index:
                    continue
                g, dist = index[contig].downstream(a, b, opts["--max-gap"])
                if g is None:
                    continue
                pid = f"{asm}|{contig}|{g[0]}|{g[1]}|{g[2]}"
                prot[(seg, i)] = (pid, dist)
                if pid not in written:
                    nt = seqs[contig][g[0] - 1:g[1]]
                    if g[2] == "-":
                        nt = genome_io.revcomp(nt)
                    faa.write(f">{pid}\n{translate(nt)}\n")
                    written.add(pid)
    tmp = os.path.join(qdir, "context.mmseqs.tmp")
    out = os.path.join(qdir, "context.mmseqs")
    subprocess.run([MMSEQS, "easy-cluster", faa_path, out, tmp, "--min-seq-id", "0.3",
                    "-c", "0.5", "--threads", str(opts["--threads"]), "-v", "1"], check=True)
    shutil.rmtree(tmp, ignore_errors=True)
    cluster = {}
    with open(out + "_cluster.tsv", encoding="ascii") as fh:
        for line in fh:
            rep, mem = line.split()
            cluster[mem] = rep

    by_stop = {}
    for r in refseq:
        if r["kind"] == "CDS":
            stop = int(r["end"]) if r["strand"] == "+" else int(r["start"])
            by_stop[(r["strand"], stop)] = r

    def refseq_gene(g):
        _, _, s0, e0, st = g.split("|")
        return by_stop.get((st, int(e0) if st == "+" else int(s0)), {})

    fields = ["segment", "q_distance", "q_locus", "q_gene", "q_product", "with_gene",
              "same_family", "top_family_count", "top_family_is_query", "n_seqs"]
    with open(os.path.join(qdir, "context.tsv"), "w", encoding="utf-8") as fh:
        fh.write("\t".join(fields) + "\n")
        for s in segs:
            seg = s["segment"]
            n = len(members[seg])
            q = prot.get((seg, 0))
            qclu = cluster.get(q[0]) if q else None
            clus = [cluster.get(prot[(seg, i)][0]) for i in range(n) if (seg, i) in prot]
            cnt = Counter(c for c in clus if c)
            top, topn = (cnt.most_common(1)[0] if cnt else (None, 0))
            r = refseq_gene(q[0]) if q else {}
            row = [seg, q[1] if q else "", r.get("locus_tag", ""), r.get("gene", ""),
                   r.get("product", ""), len(clus), cnt.get(qclu, 0) if qclu else 0,
                   topn, int(top is not None and top == qclu), n]
            fh.write("\t".join(str(x) for x in row) + "\n")
    print(f"{qdir}: context for {len(segs)} segments, {len(prot)} sequences with a downstream "
          f"gene, {len(set(cluster.values()))} protein clusters", file=sys.stderr)


if __name__ == "__main__":
    main()
