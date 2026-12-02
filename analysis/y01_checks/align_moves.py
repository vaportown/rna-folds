#!/usr/bin/env python3
"""What a structure-built model changes in an alignment of the same sequences.

Usage: align_moves.py <a.sto> <b.sto> <i-j> [<i-j> ...]

<a.sto> and <b.sto> are cmalign outputs of the same sequences (align_effect.py's
seqonly.aligned.sto and struct.aligned.sto), from models with the same match
columns. Each i-j is a pair of match columns (1-based). At every column of the
pairs, the residue each alignment places there is compared, sequence by sequence:
  same       the same residue (by its position in the sequence);
  same base  another residue of the same base: an indel placed elsewhere in a
             run of that base, an equivalent alignment;
  moved      another base, or a residue in one and a gap in the other; the
             shift is the difference in residue position.
Prints, per pair, how many sequences can pair there (Watson-Crick or G-U) in
each alignment; then, per sequence, its largest change.
"""
import sys
from collections import Counter

PAIR = {"AU", "UA", "GC", "CG", "GU", "UG"}


def read(path):
    rows, order, rf = {}, [], ""
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC RF"):
            rf += ln.split()[2]
        elif ln.strip() and not ln.startswith("#") and not ln.startswith("//"):
            n, s = ln.split()
            if n not in rows:
                order.append(n)
                rows[n] = ""
            rows[n] += s
    match = [k for k, c in enumerate(rf) if c not in ".~"]
    out = {}
    for n in order:
        k, idx = 0, []
        for ch in rows[n]:
            if ch.isalpha():
                idx.append((k, ch.upper().replace("T", "U")))
                k += 1
            else:
                idx.append(None)
        out[n] = [idx[c] for c in match]
    return order, out


def main():
    oa, A = read(sys.argv[1])
    _, B = read(sys.argv[2])
    pairs = [tuple(int(x) for x in p.split("-")) for p in sys.argv[3:]]
    names = [n for n in oa if n in B and n != "QUERY"]
    print(f"{len(names)} sequences in both alignments")

    def can(X, n, i, j):
        x, y = X[n][i - 1], X[n][j - 1]
        return bool(x and y and x[1] + y[1] in PAIR)

    for i, j in pairs:
        print(f"  {i}-{j}: can pair in {sum(can(A, n, i, j) for n in names)} (a), "
              f"{sum(can(B, n, i, j) for n in names)} (b)")
    cols = sorted({c for p in pairs for c in p})
    per_seq, cells = Counter(), Counter()
    for n in names:
        worst, mx = 0, 0
        for c in cols:
            x, y = A[n][c - 1], B[n][c - 1]
            if x == y:
                kind = "same"
            elif x and y and x[1] == y[1]:
                kind = "same base"
                worst = max(worst, 1)
            else:
                kind = "moved"
                worst = 2
                mx = max(mx, abs(x[0] - y[0]) if x and y else 99)
            cells[kind] += 1
        per_seq[("unchanged", "same base only", "moved")[worst] + (f", largest shift {mx if mx < 99 else 'to/from a gap'}" if worst == 2 else "")] += 1
    print(f"columns {cols[0]}..{cols[-1]} ({len(cols)}), cells: " + ", ".join(f"{k} {v}" for k, v in cells.most_common()))
    for k, v in sorted(per_seq.items(), key=lambda x: -x[1]):
        print(f"  {v:>4} sequences: {k}")


if __name__ == "__main__":
    main()
