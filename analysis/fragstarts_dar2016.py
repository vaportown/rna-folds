#!/usr/bin/env python3
"""Where do the Saci_0943-strand (+) fragments that end in a given window start?

A Term-seq proper pair spans one RNA fragment: read 1's 5' end is the RNA's 3'
end and read 2's 5' end is where that fragment begins (a fragmentation point,
or the RNA's own 5' end). Fragments ending in the first cluster (the hairpin's
base and the U-run) and in the second (755,585-755,620) are compared: if the
second cluster's fragments mostly begin just after the U-run, the RNAs ending
there may start there (a processing site or a promoter) rather than reading
through from Saci_0943.

Usage: fragstarts_dar2016.py <samtools> <bam> [<bam> ...]
"""
import collections
import re
import statistics
import subprocess
import sys

SAM = sys.argv[1]
BAMS = sys.argv[2:]
WINS = [("hairpin base and U-run", 755510, 755522), ("after the U-run, to Saci_0944's stop", 755523, 755606),
        ("second cluster", 755585, 755620)]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")

for bam in BAMS:
    cmd = [SAM, "view", "-F", "0x904", "-f", "0x52", "-q", "10", bam, "NC_007181.1:755400-755700"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    starts = {w: collections.Counter() for w in WINS}
    lens = {w: [] for w in WINS}
    all_starts = collections.Counter()
    for line in out.splitlines():
        f = line.split("\t", 10)
        pos, cigar, tlen = int(f[3]), f[5], int(f[8])
        ops = CIG.findall(cigar)
        if tlen == 0 or (ops[-1][1] == "S" and int(ops[-1][0]) > 3):
            continue
        end3 = pos + sum(int(n) for n, o in ops if o in "MDN=X") - 1
        a = end3 - abs(tlen) + 1
        all_starts[a] += 1
        for w in WINS:
            if w[1] <= end3 <= w[2]:
                starts[w][a] += 1
                lens[w].append(abs(tlen))
    print(bam.rsplit("/", 1)[-1])
    for w in WINS:
        c, n = starts[w], sum(starts[w].values())
        bins = collections.Counter()
        for a, k in c.items():
            bins[(a // 20) * 20] += k
        med = statistics.median(lens[w]) if lens[w] else 0
        near = sum(k for a, k in c.items() if 755519 <= a <= 755545)
        up = sum(k for a, k in c.items() if a <= 755463)
        mid = sum(k for a, k in c.items() if 755464 <= a <= 755522)
        print(f"  ends {w[1]:,}-{w[2]:,} ({w[0]}): {n} fragments, median length {med:.0f};"
              f" {near} ({100 * near / max(n, 1):.0f}%) begin at 755,519-755,545")
        print(f"    begin before the hairpin (<= 755,463, so carry all of it): {up};"
              f" from the hairpin to the U-run's end (755,464-755,522): {mid}; after the U-run: {n - up - mid}")
        print("    begin, 20-nt bins (>= 2% of them): "
              + ", ".join(f"{b:,}: {k}" for b, k in sorted(bins.items()) if k >= max(2, n // 50)))
    top = [(a, k) for a, k in all_starts.most_common() if 755440 <= a <= 755620][:8]
    print("  most frequent fragment beginnings, 755,440-755,620: " + ", ".join(f"{a:,} ({k})" for a, k in top))
