#!/usr/bin/env python3
"""Rank a query's IGR segments for homolog expansion (expand.py).

Usage: tier2.py <query dir> [--min-genera 2] [--igr-dir DIR] [--rfam-dir DIR]

Prints segment ids, one per line, best first. Takes one orientation per IGR
segment (_f, or the only one; expand.py searches both strands), drops segments
that overlap a tRNA hit of the Rfam control scan by 20 nt or more (<rfam
dir>/<chrom>.ctl.tbl, default ../rfam), keeps those whose BLAST homologs span
at least --min-genera genera, and ranks them by genera, then species. A segment
sharing half or more of its 12-mers (either strand) with a better-ranked one is
dropped as a copy of it: repeated elements (IS ends, REP-like palindromes) have
several copies per genome with identical homologs, and expanding each copy
would only repeat the same search.

Covariation needs a diverse homolog set, and breadth at this step is the best
cheap predictor found: on six recall genomes (34, 45, 54, 61, 63, 65 of the
2024 50-genome set), 76 of 82 known structured RNAs other than tRNA ranked in
the top 100 of their genome. Taxonomic depth (homologs beyond the family) did
not separate them: GTDB genera and families are shallow in some lineages, and
543 unknown Geobacter segments had such homologs. The expansion step takes the
list from the top, as far as its budget allows.
"""
import csv
import os
import sys
from collections import Counter, defaultdict

K = 12
COMP = str.maketrans("ACGU", "UGCA")


def first_seq(path):
    seq = []
    with open(path, encoding="ascii") as fh:
        fh.readline()
        for line in fh:
            if line.startswith(">"):
                break
            seq.append(line.strip())
    return "".join(seq).upper().replace("T", "U")


def kmers(seq):
    out = set()
    for s in (seq, seq.translate(COMP)[::-1]):
        for i in range(len(s) - K + 1):
            k = s[i:i + K]
            if not k.strip("ACGU"):
                out.add(k)
    return out


def overlap(a, b, c, d):
    return max(0, min(b, d) - max(a, c) + 1)


def main():
    argv = sys.argv[1:]
    opts = {"--min-genera": "2", "--igr-dir": "", "--rfam-dir": ""}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = argv.pop(0)
        else:
            pos.append(x)
    qdir = pos[0]
    root = os.path.dirname(os.path.abspath(qdir))
    igr_dir = opts["--igr-dir"] or os.path.join(root, "igr")
    rfam_dir = opts["--rfam-dir"] or os.path.join(root, "rfam")
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    igrs = {r["id"]: r for r in csv.DictReader(
        open(os.path.join(igr_dir, chrom + ".igr.tsv"), encoding="utf-8"), delimiter="\t")}
    trna = []
    tbl = os.path.join(rfam_dir, chrom + ".ctl.tbl")
    for line in open(tbl, encoding="utf-8"):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 20 or f[19] == "=" or not f[1].startswith("tRNA"):
            continue
        fs = int(igrs[f[3]]["fstart"])
        a, b = sorted((int(f[9]), int(f[10])))
        trna.append((igrs[f[3]]["contig"], fs + a - 1, fs + b - 1))
    keep = []
    for r in csv.DictReader(open(os.path.join(qdir, "segments.tsv"), encoding="utf-8"),
                            delimiter="\t"):
        seg = r["segment"]
        if seg.endswith("_r") or int(r["genera"] or 0) < int(opts["--min-genera"]):
            continue
        a, b = int(r["start"]), int(r["end"])
        if any(t == r["contig"] and overlap(a, b, c, d) >= 20 for t, c, d in trna):
            continue
        keep.append((-int(r["genera"]), -int(r["species"]), seg))
    index, sizes, out, dups = defaultdict(list), [], [], 0
    for _, _, seg in sorted(keep):
        fa = os.path.join(qdir, "seg", seg + ".fa")
        km = kmers(first_seq(fa)) if os.path.exists(fa) else set()
        hits = Counter(j for k in km for j in index.get(k, ()))
        if any(n >= 0.5 * min(len(km), sizes[j]) for j, n in hits.items()):
            dups += 1
            continue
        for k in km:
            index[k].append(len(out))
        sizes.append(len(km))
        out.append(seg)
    for seg in out:
        print(seg)
    print(f"{qdir}: {len(out)} segments for expansion ({dups} copies of better-ranked "
          f"segments dropped)", file=sys.stderr)


if __name__ == "__main__":
    main()
