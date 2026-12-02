#!/usr/bin/env python3
"""Write a test alignment with a curated structure in place of its SS_cons.

Usage: curate.py <in.sto> <out.sto> <i-j> [<i-j> ...]   (1-based columns)

<in.sto> is a one-block Stockholm file such as align_effect.py's
<tag>.test.sto. Its SS_cons line is replaced by the given pairs ('<' at i,
'>' at j, '.' elsewhere); everything else is copied unchanged.
"""
import sys


def main():
    src, dst = sys.argv[1], sys.argv[2]
    pairs = [tuple(int(x) for x in a.split("-")) for a in sys.argv[3:]]
    lines = open(src, encoding="ascii").read().splitlines()
    alen = next(len(ln.split()[1]) for ln in lines
                if ln.strip() and not ln.startswith("#") and not ln.startswith("//"))
    ss = ["."] * alen
    for i, j in pairs:
        if not 1 <= i < j <= alen or ss[i - 1] != "." or ss[j - 1] != ".":
            raise SystemExit(f"bad or overlapping pair {i}-{j}")
        ss[i - 1], ss[j - 1] = "<", ">"
    n_ss = 0
    with open(dst, "w", encoding="ascii") as out:
        for ln in lines:
            if ln.startswith("#=GC SS_cons"):
                n_ss += 1
                out.write(ln[:len(ln) - len(ln.split()[-1])] + "".join(ss) + "\n")
            else:
                out.write(ln + "\n")
    if n_ss != 1:
        raise SystemExit(f"expected one SS_cons line, found {n_ss}")
    print(f"{dst}: {len(pairs)} pairs over {alen} columns")


if __name__ == "__main__":
    main()
