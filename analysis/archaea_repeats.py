#!/usr/bin/env python3
"""Look for a CRISPR-like signature in long archaeal intergenic segments.

Usage: archaea_repeats.py <yield dir> <query dir name>:<segment> [...]

For each segment it reads the segment's own sequence, the record of that name
in <query dir>/rfam_pre.fa (<query dir>/seg/<segment>.fa holds its homologs
too), and reports
  - the repeat unit: the 20-mer seen most often, its copies and their spacing;
  - how much of the segment lies in 20-mers seen 3 or more times;
  - the annotated genes within 3 kb of the segment
    (annot/<accession>.genes.tsv, accession from <query dir>/chrom.txt).
Reads only; writes nothing.
"""
import collections
import os
import statistics
import sys

K = 20
FLANK = 3000


def read_record(path, name):
    seq, keep, found = [], False, False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                keep = line[1:].split()[0] == name
                found = found or keep
            elif keep:
                seq.append(line.strip().upper())
    if not found:
        sys.exit(f"{name} not in {path}")
    return "".join(seq)


def main():
    root = sys.argv[1]
    for arg in sys.argv[2:]:
        qdir, seg = arg.split(":")
        q = os.path.join(root, qdir)
        s = read_record(os.path.join(q, "rfam_pre.fa"), seg)
        pos = collections.defaultdict(list)
        for i in range(len(s) - K + 1):
            pos[s[i:i + K]].append(i)
        top = max(pos.items(), key=lambda kv: len(kv[1]))
        gaps = [b - a for a, b in zip(top[1], top[1][1:])]
        covered = set()
        for kmer, ps in pos.items():
            if len(ps) >= 3:
                for p in ps:
                    covered.update(range(p, p + K))
        parts = seg.split("_")
        lo, hi = int(parts[1]), int(parts[2])
        print(f"== {qdir} {seg}: {len(s)} nt")
        print(f"   most frequent {K}-mer: {len(top[1])} copies, spacing "
              f"{min(gaps) if gaps else '-'}..{max(gaps) if gaps else '-'} "
              f"(median {statistics.median(gaps) if gaps else '-'})")
        print(f"   in {K}-mers seen 3+ times: {len(covered)} nt "
              f"({100.0 * len(covered) / len(s):.0f}%)")
        acc = open(os.path.join(q, "chrom.txt")).read().split()[0]
        genes = os.path.join(root, "annot", acc + ".genes.tsv")
        with open(genes) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                a, b = int(f[0]), int(f[1])
                if b >= lo - FLANK and a <= hi + FLANK:
                    print(f"   gene {a}-{b} {f[2]} {f[3]} {f[5] or '-'}: {f[6]}")


if __name__ == "__main__":
    main()
