#!/usr/bin/env python3
"""Merge IGR databases into one, each genome taken from one source only.

Usage: combine_db.py <out.fa> <db.fa>...

The yield groups' databases (data/yield/igrdb/<group>.fa) and the recall
database cover different genomes, mostly, but a genome can sit in two of them,
and igr_db.py names a genome's records <accession>|<contig>|<start>-<end>. A
genome's records are copied from the first database that has it, so the merged
database holds each IGR once. Index the result with esl-sfetch --index.
"""
import os
import sys


def main():
    out, srcs = sys.argv[1], sys.argv[2:]
    seen = set()
    per = []
    with open(out + ".part", "w", encoding="ascii") as fo:
        for src in srcs:
            mine, keep, n = set(), False, 0
            with open(src, encoding="ascii") as fh:
                for line in fh:
                    if line.startswith(">"):
                        acc = line[1:].split("|", 1)[0]
                        keep = acc in mine or acc not in seen
                        if keep and acc not in mine:
                            mine.add(acc)
                        n += keep
                    if keep:
                        fo.write(line)
            seen |= mine
            per.append((src, len(mine), n))
    os.replace(out + ".part", out)
    for src, g, n in per:
        print(f"{src}: {g} genomes, {n} records", file=sys.stderr)
    print(f"{out}: {len(seen)} genomes", file=sys.stderr)


if __name__ == "__main__":
    main()
