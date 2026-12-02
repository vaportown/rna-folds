#!/usr/bin/env python3
"""Reverse-complement a one-block Stockholm alignment and its SS_cons.

Usage: revcomp_sto.py <in.sto> <out.sto>

y07 was frozen and tested on the + strand of its genome, but the RNA lies on
the - strand, rpsF's (LOG.md, 2026-11-30 evening). The covariation statistic
is the same on both strands; base-pair types and drawings are not. This
writes the alignment as the RNA reads: every row reversed and complemented
(gaps kept), and SS_cons reversed with '<' and '>' swapped, so column c of the
input becomes column L + 1 - c and a pair i-j becomes (L+1-j)-(L+1-i).
Other #=GC lines are dropped; #=GF and #=GS lines are copied.
"""
import sys

COMP = str.maketrans("ACGTUNRYKMSWBDHVacgtunrykmswbdhv", "UGCAANYRMKSWVHDBugcaanyrmkswvhdb")
SWAP = str.maketrans("<>()[]{}", "><)(][}{")


def main():
    src, dst = sys.argv[1], sys.argv[2]
    lines = open(src, encoding="ascii").read().splitlines()
    out, n_rows = [], 0
    for ln in lines:
        if not ln.strip() or ln.startswith("# STOCKHOLM") or ln.startswith("//"):
            out.append(ln)
        elif ln.startswith("#=GC SS_cons "):
            seq = ln.split()[-1]
            out.append(ln[:len(ln) - len(seq)] + seq[::-1].translate(SWAP))
        elif ln.startswith("#=GC"):
            continue
        elif ln.startswith("#"):
            out.append(ln)
        else:
            seq = ln.split()[-1]
            out.append(ln[:len(ln) - len(seq)] + seq[::-1].translate(COMP))
            n_rows += 1
    open(dst, "w", encoding="ascii").write("\n".join(out) + "\n")
    print(f"{dst}: {n_rows} rows reverse-complemented")


if __name__ == "__main__":
    main()
