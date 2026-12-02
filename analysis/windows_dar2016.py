#!/usr/bin/env python3
"""Exact per-library counts of RNA 3' ends on Saci_0943's strand (+) in given
windows, with analyze_dar2016.py's conventions: read 1, MAPQ >= 10, neither
secondary nor supplementary; a reverse-strand read 1's 3'-most aligned base is
the RNA's 3' end; reads whose 5' end was soft-clipped by 1-3 nt are counted
apart (in brackets), more clipping is left out. Unlike ends_window.tsv, no
position is dropped for having a single read, so windows that match
report.txt's bins reproduce them exactly.

Usage: windows_dar2016.py <samtools> <map dir> <lib,lib,...> <start-end> [<start-end> ...]
"""
import os
import re
import subprocess
import sys

SAM, MAP, LIBS = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
WINS = [tuple(int(x) for x in w.replace(",", "").split("-")) for w in sys.argv[4:]]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
lo, hi = min(a for a, _ in WINS), max(b for _, b in WINS)
n = {(w, lib): [0, 0] for w in WINS for lib in LIBS}
for lib in LIBS:
    cmd = [SAM, "view", "-F", "0x904", "-f", "0x50", "-q", "10",
           os.path.join(MAP, lib + ".bam"), f"NC_007181.1:{lo}-{hi}"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split("\t", 10)
        pos, ops = int(f[3]), CIG.findall(f[5])
        end3 = pos + sum(int(k) for k, o in ops if o in "MDN=X") - 1
        clip5 = int(ops[-1][0]) if ops[-1][1] == "S" else 0
        if clip5 > 3:
            continue
        for w in WINS:
            if w[0] <= end3 <= w[1]:
                n[(w, lib)][0 if clip5 == 0 else 1] += 1
for w in WINS:
    print(f"{w[0]:,}-{w[1]:,}: " + ", ".join(f"{lib} {n[(w, lib)][0]} [{n[(w, lib)][1]}]" for lib in LIBS))
