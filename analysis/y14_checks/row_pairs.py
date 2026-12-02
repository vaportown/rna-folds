#!/usr/bin/env python3
"""Residues of one row at each base pair of an alignment's SS_cons.

Usage: row_pairs.py <alignment.sto> <row name> [<row name> ...]

SS_cons may use <>, (), [], {} and Aa-style pseudoknot letters. Pairs are
listed 5' to 3' with the alignment's columns, the rows' residues and whether
they can pair (Watson-Crick or G-U).
"""
import sys

OPEN, CLOSE = "<([{", ">)]}"
PAIRS = {"AU", "UA", "GC", "CG", "GU", "UG"}


def read(path):
    rows, ss = {}, ""
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC SS_cons"):
            ss += ln.split()[2]
        elif ln.strip() and not ln.startswith("#") and not ln.startswith("//"):
            n, s = ln.split()
            rows[n] = rows.get(n, "") + s
    return rows, ss


def pairs_of(ss):
    stack, out = {}, []
    for k, c in enumerate(ss):
        if c in OPEN:
            stack.setdefault(c, []).append(k)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            out.append((stack[o].pop(), k))
        elif c.isalpha() and c.isupper():
            stack.setdefault(c, []).append(k)
        elif c.isalpha() and c.islower():
            out.append((stack[c.upper()].pop(), k))
    return sorted(out)


def main():
    rows, ss = read(sys.argv[1])
    ps = pairs_of(ss)
    for name in sys.argv[2:]:
        r = rows[name]
        ok = 0
        cells = []
        for i, j in ps:
            a, b = r[i].upper().replace("T", "U"), r[j].upper().replace("T", "U")
            good = (a + b) in PAIRS
            ok += good
            cells.append(f"{i + 1}-{j + 1} {a}{b}{'' if good else '*'}")
        print(f"{name}: {ok}/{len(ps)} pairs can form (* = cannot)")
        for k in range(0, len(cells), 6):
            print("   " + "   ".join(cells[k:k + 6]))


if __name__ == "__main__":
    main()
