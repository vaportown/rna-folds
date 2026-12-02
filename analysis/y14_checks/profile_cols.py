#!/usr/bin/env python3
"""Per-column conservation of a test alignment, labelled with the query's genome positions.

Usage: profile_cols.py <aligned.sto> <test.sto> <query first position> <col from> <col to> [<i-j> ...]

<aligned.sto> is align_effect.py's <tag>.aligned.sto: cmalign output that
still holds the QUERY row, with RF marking the match columns. <test.sto> is
the matching <tag>.test.sto (match columns only, QUERY dropped). Match column
m of the test alignment is mapped to the genome position of the QUERY residue
in it (query first position + residues before it; '-' when QUERY has a gap).
The optional pairs (1-based test columns) label each column's partner.
For each column from..to: position, QUERY base, the commonest base and its
share of the sequences with a base there, and the gap share.
"""
import collections
import sys


def read_sto(path):
    rows, gc = {}, {}
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC "):
            _, tag, s = ln.split()
            gc[tag] = gc.get(tag, "") + s
        elif ln.strip() and not ln.startswith("#") and not ln.startswith("//"):
            n, s = ln.split()
            rows[n] = rows.get(n, "") + s
    return rows, gc


def main():
    aligned, test, first, c0, c1 = sys.argv[1:6]
    first, c0, c1 = int(first), int(c0), int(c1)
    partner = {}
    for a in sys.argv[6:]:
        i, j = (int(x) for x in a.split("-"))
        partner[i], partner[j] = j, i
    arows, agc = read_sto(aligned)
    q = arows["QUERY"]
    match = [k for k, c in enumerate(agc["RF"]) if c not in ".~"]
    pos, k = {}, 0
    for cidx, ch in enumerate(q):
        if ch.isalpha():
            pos[cidx] = (first + k, ch.upper().replace("T", "U"))
            k += 1
    trows, _ = read_sto(test)
    n = len(trows)
    print(f"{n} sequences; columns {c0}-{c1}")
    print(f"{'col':>4} {'pos':>8} {'q':>2} {'pair':>5} {'top':>4} {'share':>6} {'gaps':>5}")
    for m in range(c0, c1 + 1):
        p, qb = pos.get(match[m - 1], ("-", "-"))
        cnt = collections.Counter(s[m - 1].upper().replace("T", "U") for s in trows.values())
        bases = {b: v for b, v in cnt.items() if b.isalpha()}
        nb = sum(bases.values())
        top, tv = max(bases.items(), key=lambda kv: kv[1]) if bases else ("-", 0)
        pr = str(partner.get(m, ""))
        print(f"{m:>4} {p:>8} {qb:>2} {pr:>5} {top:>4} {tv / max(nb, 1):6.0%} {(n - nb) / n:5.0%}")


if __name__ == "__main__":
    main()
