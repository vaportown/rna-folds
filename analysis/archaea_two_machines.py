#!/usr/bin/env python3
"""Archaea wave 1: the four long segments that were part done on the
arm64 machine when the run moved to the x86_64 machine, compared file by file
(2026-12-01).

Usage: archaea_two_machines.py <arm64-before dir> <repo>

<arm64-before dir> holds the arm64 machine's copies of the files that the x86_64 machine's
results replaced. A file not in it was identical on both
machines. For each round's files that the arm64 machine had finished: models (lines
other than DATE and COM), the kept hits (r<k>.coords) and the full search
table (r<k>.tbl: target window, from, to, strand). Empty arm64 files were
still being written when the run paused.
"""
import os
import sys

SEGS = ["y24-Acidianus_sulfidivorans_JP7/exp_archaea/q00980_2175005_2175858",
        "y27-Methanosalsum_zhilinae_DSM_4017/exp_archaea/q00903_1678077_1679760",
        "y28-Methanoculleus_receptaculi/exp_archaea/q00368_831022_832390",
        "y28-Methanoculleus_receptaculi/exp_archaea/q00369_832689_834322"]


def lines(p):
    with open(p, encoding="utf-8") as fh:
        return fh.read().splitlines()


def tbl(p):
    return [tuple(f[i] for i in (0, 7, 8, 9)) for f in (x.split() for x in lines(p))
            if f and not f[0].startswith("#")]


def main():
    before, repo = sys.argv[1], sys.argv[2]
    for seg in SEGS:
        rel = os.path.join("data/yield", seg)
        print(f"== {seg.split('/')[0].split('-')[0]} {seg.rsplit('/', 1)[1]}")
        for f in ("r1.cm", "r1.coords", "r1.sto", "r1.tbl", "r2.cm", "r2.coords", "r2.sto", "r2.tbl"):
            new = os.path.join(repo, rel, f)
            old = os.path.join(before, rel, f)
            if not os.path.exists(old):
                state = "same file" if os.path.exists(new) else "not on either"
                print(f"   {f}: {state}")
                continue
            if os.path.getsize(old) == 0:
                print(f"   {f}: empty on the arm64 machine (being written when the run paused)")
                continue
            a, b = lines(old), lines(new)
            if f.endswith(".cm"):
                da = [x for x in a if not x.startswith(("DATE ", "COM "))]
                db = [x for x in b if not x.startswith(("DATE ", "COM "))]
                print(f"   {f}: {'identical apart from DATE and COM lines' if da == db else 'differs beyond DATE and COM'}")
            elif f.endswith(".coords"):
                sa, sb = set(a), set(b)
                print(f"   {f}: arm64 {len(a)} kept hits, x86_64 {len(b)}; identical {len(sa & sb)}; "
                      f"same order of windows {[x.split('/')[0] for x in a] == [x.split('/')[0] for x in b]}")
                for x in sorted(sa - sb)[:4]:
                    print("      arm64 only: ", x.split()[0])
                for x in sorted(sb - sa)[:4]:
                    print("      x86_64 only:", x.split()[0])
            elif f.endswith(".tbl"):
                ta, tb = tbl(old), tbl(new)
                print(f"   {f}: arm64 {len(ta)} rows, x86_64 {len(tb)}; identical spans {len(set(ta) & set(tb))}")
            else:
                print(f"   {f}: {'identical' if a == b else 'differs'}")
        mtimes = {f: os.path.getmtime(os.path.join(before, rel, f)) for f in ("r1.tbl", "r2.tbl")
                  if os.path.exists(os.path.join(before, rel, f))}
        if len(mtimes) == 2 and mtimes["r2.tbl"] < mtimes["r1.tbl"]:
            print("   note: the arm64 machine's round-2 files are older than its round-1 files, left by an earlier attempt")


if __name__ == "__main__":
    main()
