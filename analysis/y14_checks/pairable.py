#!/usr/bin/env python3
"""How often two columns of an alignment can pair.

Usage: pairable.py <alignment.sto> <i-j> [<i-j> ...]   (1-based columns of the file)

For each column pair: sequences with a residue at both columns, the share of
those that are Watson-Crick or G-U, the share with a gap at either column, and
the four commonest pair types.
"""
import sys
from collections import Counter

PAIRS = {"AU", "UA", "GC", "CG", "GU", "UG"}


def read_sto(path):
    rows = {}
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#") or ln.startswith("//") or not ln.strip():
            continue
        n, s = ln.split()
        rows[n] = rows.get(n, "") + s
    return rows


def main():
    rows = read_sto(sys.argv[1])
    n_all = len(rows)
    print(f"{n_all} sequences")
    print(f"{'pair':>9} {'both':>5} {'WC/GU':>7} {'gap':>6}  commonest")
    for arg in sys.argv[2:]:
        i, j = (int(x) for x in arg.split("-"))
        c, both = Counter(), 0
        for s in rows.values():
            a, b = s[i - 1].upper().replace("T", "U"), s[j - 1].upper().replace("T", "U")
            if a.isalpha() and b.isalpha():
                both += 1
                c[a + b] += 1
        ok = sum(v for k, v in c.items() if k in PAIRS)
        top = ", ".join(f"{k} {v}" for k, v in c.most_common(4))
        print(f"{arg:>9} {both:>5} {ok / max(both, 1):7.0%} {(n_all - both) / n_all:6.0%}  {top}")


if __name__ == "__main__":
    main()
