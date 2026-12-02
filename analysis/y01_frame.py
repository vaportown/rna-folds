#!/usr/bin/env python3
"""Is y01 part of an N-terminal extension of atpE? Open reading frame upstream of the start.

Usage: y01_frame.py <leaders prefix> <y01 hits tblout>

Leaders (leaders.py) end 30 nt into the gene, so the start codon is at len-30.
For each leader with ATG/GTG/TTG there, walk upstream in atpE's frame to the
first stop (TAA, TAG, TGA) and report how far the frame stays open before the
start, and whether it is open across y01's hit (+ strand hits with E <= 1e-5).
An extension through y01 would keep the frame open across the hit in most
homologs; the same is asked of y01- leaders over the matching stretch
(80-140 nt before the start).
"""
import sys
from collections import Counter

STOPS = {"TAA", "TAG", "TGA"}


def read_fasta(path):
    out, name = {}, None
    for ln in open(path, encoding="ascii"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(ln.strip())
    return {k: "".join(v).upper().replace("U", "T") for k, v in out.items()}


def main():
    prefix, tbl = sys.argv[1], sys.argv[2]
    seqs = read_fasta(prefix + ".fa")
    hit = {}
    for ln in open(tbl, encoding="ascii"):
        if ln.startswith("#"):
            continue
        f = ln.split()
        if f[9] != "+" or float(f[15]) > 1e-5:
            continue
        a, b = int(f[7]), int(f[8])
        if f[0] not in hit or float(f[15]) < hit[f[0]][2]:
            hit[f[0]] = (a, b, float(f[15]))
    rows = {"y01+": [], "y01-": []}
    for n, s in seqs.items():
        st = len(s) - 30
        if st < 30 or s[st:st + 3] not in ("ATG", "GTG", "TTG"):
            continue
        # first in-frame stop upstream: open length in nt before the start
        p = st - 3
        while p >= 0 and s[p:p + 3] not in STOPS:
            p -= 3
        open_nt = st - (p + 3) if p >= 0 else None   # None: open to the leader's 5' end
        if n in hit:
            a, b, _ = hit[n]
            # open across the hit's 5' end?
            across = (open_nt is None) or (st - open_nt <= a - 1)
            inside = p >= 0 and a - 1 <= p <= b - 1
            rows["y01+"].append((open_nt, across, inside, st - (a - 1), st - b))
        else:
            if st < 140:
                continue
            across = (open_nt is None) or (open_nt >= 140)
            rows["y01-"].append((open_nt, across, None, None, None))
    for g, v in rows.items():
        n = len(v)
        acr = sum(1 for x in v if x[1])
        print(f"== {g}: {n} leaders; frame open across the {'hit' if g == 'y01+' else '80-140 nt stretch'}: {acr}")
        bins = Counter()
        for x in v:
            o = x[0]
            bins["open to 5' end" if o is None else ("<30" if o < 30 else "<60" if o < 60 else "<90" if o < 90
                                                     else "<120" if o < 120 else "<150" if o < 150 else ">=150")] += 1
        print("   open length before the start (nt):", dict(sorted(bins.items())))
        if g == "y01+":
            ins = sum(1 for x in v if x[2])
            print(f"   first upstream stop lies inside the hit: {ins} of {n}")
            d5 = sorted(x[3] for x in v)
            d3 = sorted(x[4] for x in v)
            print(f"   hit 5' end, nt before the start: median {d5[len(d5) // 2]}; hit 3' end: median {d3[len(d3) // 2]}")


if __name__ == "__main__":
    main()
