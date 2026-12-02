#!/usr/bin/env python3
"""Does y01's first hairpin loop pair with atpE's Shine-Dalgarno region?

Usage: y01_sd_check.py <repo> <test dir> [rows to print]

In Edaphobacter paludis (NZ_CP121194.1, + strand; true positions, rowpos.py)
helix 1 is 2623408-2623446 with the loop CCUCC at 2623425-2623429, and the
atpE start codon is at 2623531 after two SD-like stretches, GGGAG at
2623512-2623516 and AGGAG at 2623519-2623523; CUCCC (2623427-2623431) is
perfectly complementary to GGGAG. For every held-out hit (aligned.sto of
prereg_test.py), cuts out by the query row:
  loopwin  2623420-2623436 (the loop and the inner stem)
  sdwin    2623505-2623530 (from helix 2's end to the start codon)
  start    2623531-2623533
and reports: start codon in place; an SD core (GGAG, GAGG, AGGA) 4-15 nt
before it; the longest run of contiguous Watson-Crick or GU pairs between
loopwin and sdwin (antiparallel); and the same run length against sdwin
shuffled (mononucleotide, 20 shuffles, the mean) and against a control
window of sdwin's length taken from 2623475-2623500 (helix 4's 3' side and
the linker), which is not an SD.
"""
import os
import random
import re
import sys
from collections import Counter

repo, tdir = sys.argv[1], sys.argv[2]
nprint = int(sys.argv[3]) if len(sys.argv) > 3 else 20
sys.path.insert(0, os.path.join(repo, "pipeline"))
import prereg  # noqa: E402
import rowpos  # noqa: E402

LEAD = "y01_q01321_2623386_2623550"
labels, true = rowpos.positions(os.path.join(repo, "prereg"), LEAD, os.path.join(repo, "data", "genomes"))
names, aseq, gc = prereg.read_sto(os.path.join(tdir, "aligned.sto"))
col, k = {}, 0
for c, ch in enumerate(aseq["QUERY"]):
    if ch.isalpha():
        col[true[k]] = c
        k += 1

PAIR = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def seg(row, lo, hi):
    a = min(col[p] for p in range(lo, hi + 1) if p in col)
    b = max(col[p] for p in range(lo, hi + 1) if p in col)
    return "".join(x for x in row[a:b + 1] if x.isalpha()).upper().replace("U", "T")


def longest_run(x, y):
    """Longest run of contiguous pairs between x (5'->3') and y (5'->3'), antiparallel."""
    best = 0
    ry = y[::-1]
    for off in range(-len(ry) + 1, len(x)):
        run = 0
        for i in range(len(x)):
            j = i - off
            if 0 <= j < len(ry) and (x[i], ry[j]) in PAIR:
                run += 1
                best = max(best, run)
            else:
                run = 0
    return best


random.seed(11)
rows = [n for n in names if n != "QUERY"]
st = Counter()
runs, nulls, ctrl = [], [], []
loops = Counter()
print(f"{'hit':<46} {'loopwin':<18} {'sdwin':<28} start run")
for n in ["QUERY"] + rows:
    r = aseq[n]
    lw, sw, s3 = seg(r, 2623420, 2623436), seg(r, 2623505, 2623530), seg(r, 2623531, 2623533)
    cw = seg(r, 2623475, 2623500)
    lr = longest_run(lw, sw)
    if n == "QUERY" or rows.index(n) < nprint:
        print(f"{n[:46]:<46} {lw:<18} {sw:<28} {s3:<5} {lr}")
    if n == "QUERY":
        continue
    st["rows"] += 1
    if s3 in ("ATG", "GTG", "TTG"):
        st["start"] += 1
    if re.search(r"(GGAG|GAGG|AGGA)", sw[-19:-4] if len(sw) >= 19 else sw):
        st["sd"] += 1
    runs.append(lr)
    sh = []
    for _ in range(20):
        t = list(sw)
        random.shuffle(t)
        sh.append(longest_run(lw, "".join(t)))
    nulls.append(sum(sh) / len(sh))
    ctrl.append(longest_run(lw, cw))
    m = re.search(r"C[CT]TCC|CCTC", lw)
    loops["anti-SD-like (CYUCC or CCUC) in loopwin" if m else "no CCUC-like in loopwin"] += 1


def dist(v):
    c = Counter(v)
    return dict(sorted(c.items()))


print(f"\n{st['rows']} hits; start codon in place {st['start']}; SD core 4-15 nt before it {st['sd']}")
print("anti-SD-like loop:", dict(loops))
print("longest loop-SD run (nt):", dist(runs))
print(f"mean run: loop-SD {sum(runs) / len(runs):.2f}; loop-shuffled SD {sum(nulls) / len(nulls):.2f}; "
      f"loop-control window {sum(ctrl) / len(ctrl):.2f}")
print("runs >= 5: loop-SD", sum(1 for x in runs if x >= 5), "; control window", sum(1 for x in ctrl if x >= 5),
      "; shuffled (mean of 20 per hit, >= 5)", sum(1 for x in nulls if x >= 5))
