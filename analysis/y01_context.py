#!/usr/bin/env python3
"""Where do y01's held-out hits lie relative to atpE?

Usage: y01_context.py <hits.tbl> <atpE leaders tsv> [--up 300]

hits.tbl: cmsearch tblout over the dense IGR database, whose records are named
acc|contig|a-b (a-b on the contig's + strand). The leaders tsv (leaders.py)
gives each genome's atpE gene: contig, gene_start, gene_end, strand.
A hit is "atpE leader" when it lies on atpE's strand and ends at most --up nt
before the gene's start (it may overlap the start codon by up to 30 nt).
Prints the counts and the hits that are not atpE leaders, with their nearest
atpE gene if it is on another contig or far away.
"""
import csv
import sys


def main():
    tbl, tsv = sys.argv[1], sys.argv[2]
    up = int(sys.argv[sys.argv.index("--up") + 1]) if "--up" in sys.argv else 300
    genes = {}
    for r in csv.DictReader(open(tsv, encoding="utf-8"), delimiter="\t"):
        genes.setdefault(r["accession"], []).append(
            (r["contig"], int(r["gene_start"]), int(r["gene_end"]), r["strand"]))
    n = {"atpE leader": 0, "other": 0, "no atpE call": 0}
    other = []
    for ln in open(tbl, encoding="ascii"):
        if ln.startswith("#"):
            continue
        f = ln.split()
        acc, contig, span = f[0].split("|")
        a = int(span.split("-")[0])
        fr, to, st = int(f[7]), int(f[8]), f[9]
        lo, hi = a + min(fr, to) - 1, a + max(fr, to) - 1
        if acc not in genes:
            n["no atpE call"] += 1
            other.append((f[0], fr, to, st, f[15], "genome has no atpE call"))
            continue
        hit = False
        for c, gs, ge, gst in genes[acc]:
            if c != contig or gst != st:
                continue
            if st == "+" and -30 <= gs - hi <= up:
                hit = True
            if st == "-" and -30 <= lo - ge <= up:
                hit = True
        if hit:
            n["atpE leader"] += 1
        else:
            n["other"] += 1
            near = min(((abs((gs if st == "+" else ge) - (hi if st == "+" else lo)), c, gs, ge, gst)
                        for c, gs, ge, gst in genes[acc]), default=None)
            other.append((f[0], fr, to, st, f[15], f"nearest atpE {near}"))
    print(n)
    for o in other:
        print("\t".join(str(x) for x in o))


if __name__ == "__main__":
    main()
