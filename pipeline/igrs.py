#!/usr/bin/env python3
"""Write the intergenic regions (IGRs) of one genome.

Usage: igrs.py <genome.fna.gz> <genes.gff.gz> <out prefix> [--min 50] [--max 3000] [--flank 20]

Writes <prefix>.igr.tsv (id, contig, start, end, length, type, flank start,
flank end) and <prefix>.igr.fa, the + strand sequence of each IGR plus
--flank nt into the neighbouring genes on both sides (riboswitches often
reach into the start codon). Types follow genome_io.igrs: '++' and '--' lie
upstream of a gene on that strand, '-+' is divergent, '+-' convergent, and an
'e' marks a contig end.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402


def main():
    argv = sys.argv[1:]
    opts = {"--min": 50, "--max": 3000, "--flank": 20}
    pos = []
    while argv:
        a = argv.pop(0)
        if a in opts:
            opts[a] = int(argv.pop(0))
        else:
            pos.append(a)
    fna, gff, prefix = pos
    seqs = genome_io.read_fasta(fna)
    cds = genome_io.read_cds(gff)
    fl = opts["--flank"]
    n = 0
    with open(prefix + ".igr.tsv", "w", encoding="utf-8") as tsv, \
            open(prefix + ".igr.fa", "w", encoding="utf-8") as fa:
        tsv.write("id\tcontig\tstart\tend\tlength\ttype\tfstart\tfend\n")
        for contig, s, e, typ, _l, _r in genome_io.igrs(seqs, cds, opts["--min"], opts["--max"]):
            seq = seqs[contig]
            fs, fe = max(1, s - fl), min(len(seq), e + fl)
            n += 1
            iid = f"q{n:05d}"
            tsv.write(f"{iid}\t{contig}\t{s}\t{e}\t{e - s + 1}\t{typ}\t{fs}\t{fe}\n")
            fa.write(f">{iid}\n{seq[fs - 1:fe]}\n")
    print(f"{prefix}: {n} IGRs", file=sys.stderr)


if __name__ == "__main__":
    main()
