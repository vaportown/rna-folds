#!/usr/bin/env python3
"""Count base-pair types at the SS_cons pairs of a Stockholm alignment, as
read (the frozen + orientation) and as the reverse complement would read them.
On the other strand a G-U or U-G pair becomes A-C or C-A, and A-C/C-A become
U-G/G-U; Watson-Crick pairs stay Watson-Crick. More G-U than A-C at the pairs
favours the strand as read.

Usage: pair_types.py <alignment.sto> [--skip NAME]...
"""
import sys

WC = {"AU", "UA", "GC", "CG"}
WOBBLE = {"GU", "UG"}
SWAP = {"AC", "CA"}   # become wobbles on the other strand


def read_sto(path, skip):
    seqs, ss = {}, ""
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC") and ln.split()[1] == "SS_cons":
            ss += ln.split()[2]
        elif ln.strip() and not ln.startswith(("#", "//")):
            name, s = ln.split()[:2]
            if name not in skip:
                seqs[name] = seqs.get(name, "") + s.upper().replace("T", "U")
    return seqs, ss


def pairs_of(ss):
    stack, out = {}, []
    for i, c in enumerate(ss):
        if c in "<([{":
            stack.setdefault(c, []).append(i)
        elif c in ">)]}":
            o = {">": "<", ")": "(", "]": "[", "}": "{"}[c]
            out.append((stack[o].pop(), i))
    return sorted(out)


def main():
    argv = sys.argv[1:]
    skip = {argv[i + 1] for i, x in enumerate(argv) if x == "--skip"}
    path = argv[0]
    seqs, ss = read_sto(path, skip)
    ps = pairs_of(ss)
    tot = {"wc": 0, "wobble": 0, "ac_ca": 0, "other": 0, "gap": 0}
    for i, j in ps:
        row = {"wc": 0, "wobble": 0, "ac_ca": 0, "other": 0, "gap": 0}
        for s in seqs.values():
            p = s[i] + s[j]
            k = ("gap" if "-" in p or "." in p else "wc" if p in WC else "wobble" if p in WOBBLE
                 else "ac_ca" if p in SWAP else "other")
            row[k] += 1
        for k in row:
            tot[k] += row[k]
    n = sum(tot.values()) - tot["gap"]
    print(f"{path}: {len(seqs)} sequences, {len(ps)} pairs, {n} paired cells without gaps")
    print(f"  as read (+):          Watson-Crick {tot['wc']}, G-U/U-G {tot['wobble']}, "
          f"mismatch {tot['ac_ca'] + tot['other']} (A-C/C-A {tot['ac_ca']})")
    print(f"  reverse complement:   Watson-Crick {tot['wc']}, G-U/U-G {tot['ac_ca']}, "
          f"mismatch {tot['wobble'] + tot['other']} (A-C/C-A {tot['wobble']})")


if __name__ == "__main__":
    main()
