#!/usr/bin/env python3
"""Could E. paludis's in-frame GUG in y01 start an atpE extension in other leaders?

Usage: gug_frame.py <seqonly.aligned.sto> [<codon col> <start col>]

The alignment is align_effect.py's sequence-only cmalign output (with inserts).
Match column 73 holds E. paludis's GUG at 2,623,477 and column 126 the A of
atpE's AUG at 2,623,531 (defaults; the query row's genome labels from 2,623,516
on are one too low, prereg/README.md, so column 127 is labelled 2,623,531). For every row: the codon at the first
column, whether atpE's start codon (AUG, GUG or UUG) sits at the second, and,
when both are present, whether the codon is in frame with it and the frame is
open (no UAA, UAG or UGA) between them.
"""
import sys
from collections import Counter

path = sys.argv[1]
c1, c2 = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (73, 126)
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
START = {"AUG", "GUG", "UUG"}
STOP = {"UAA", "UAG", "UGA"}
tally = Counter()
for n in order:
    r = rows[n]
    seq = "".join(ch for ch in r if ch.isalpha()).upper().replace("T", "U")
    idx, k = [], 0
    for ch in r:
        idx.append(k if ch.isalpha() else None)
        k += ch.isalpha()
    i1, i2 = idx[match[c1 - 1]], idx[match[c2 - 1]]
    cod = seq[i1:i1 + 3] if i1 is not None else "gap"
    st = seq[i2:i2 + 3] if i2 is not None else "gap"
    if n == "QUERY":
        d = i2 - i1
        print(f"QUERY: {cod} ... {st}, distance {d}, in frame {d % 3 == 0}, stops "
              f"{sum(seq[p:p + 3] in STOP for p in range(i1, i2, 3))}")
        continue
    if cod not in START:
        tally["no start codon at the GUG column"] += 1
        continue
    if st not in START:
        tally["start codon; atpE's start not at its column"] += 1
        continue
    d = i2 - i1
    if d % 3:
        tally["start codon; out of frame with atpE"] += 1
    elif any(seq[p:p + 3] in STOP for p in range(i1, i2, 3)):
        tally["start codon; in frame, but a stop before atpE"] += 1
    else:
        tally["start codon; in frame and open to atpE"] += 1
tot = sum(tally.values())
print(f"{tot} rows")
for k, v in tally.most_common():
    print(f"  {v:>4}  {k}")
