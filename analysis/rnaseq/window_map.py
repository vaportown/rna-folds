#!/usr/bin/env python3
"""Map RNA-seq reads to one genome window, ungapped, from exact k-mer seeds.

Usage: window_map.py <genome.fna[.gz]> <contig> <lo> <hi> <out prefix> [--k 20] [--mm 3] [--min 30]
       (FASTQ, uncompressed, on stdin)

lo-hi are 1-based genome coordinates on the contig's + strand. The window's
+ strand and its reverse complement are indexed by every k-mer that occurs once
in the two together. A read is tried at seeds 0, k, 2k, ... of its sequence;
a seed hit fixes the read's start, and the read is kept when it lies wholly
inside the window with at most --mm mismatches. Reads are first cut at an
Illumina adapter (AGATCGGAAG) and trailing poly-G (two-colour no-signal) runs,
and dropped when shorter than --min.

Outputs:
  <prefix>.cov.tsv  pos (genome), then for reads on the + and - strand of the
                    genome: coverage, read 5' ends and read 3' ends as sequenced
                    (cov_p cov_m s5_p s5_m e3_p e3_m), and the 3' ends of reads
                    cut at the adapter (t3_p t3_m): there the insert was shorter
                    than the read, so the read's 3' end is the insert's end
  <prefix>.summary  reads in, reads kept per strand, reads cut at the adapter,
                    mismatch histogram, reads dropped as too short
"""
import gzip
import re
import sys
from collections import Counter

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def read_contig(path, contig):
    seq, on = [], False
    fh = gzip.open(path, "rt", encoding="ascii") if path.endswith(".gz") else open(path, encoding="ascii")
    for ln in fh:
        if ln.startswith(">"):
            if on:
                break
            on = ln[1:].split()[0] == contig
        elif on:
            seq.append(ln.strip())
    if not seq:
        raise SystemExit(f"{contig} not in {path}")
    return "".join(seq).upper()


def main():
    a = sys.argv[1:]
    opt = {"--k": 20, "--mm": 3, "--min": 30}
    for o in list(opt):
        if o in a:
            i = a.index(o)
            opt[o] = int(a[i + 1])
            del a[i:i + 2]
    fna, contig, lo, hi, prefix = a[0], a[1], int(a[2]), int(a[3]), a[4]
    k, mm, mn = opt["--k"], opt["--mm"], opt["--min"]
    g = read_contig(fna, contig)
    hi = min(hi, len(g))
    w = g[lo - 1:hi]
    L = len(w)
    wr = rc(w)
    cnt = Counter()
    for s in (w, wr):
        for i in range(L - k + 1):
            cnt[s[i:i + k]] += 1
    idx = {}
    for strand, s in (("+", w), ("-", wr)):
        for i in range(L - k + 1):
            km = s[i:i + k]
            if cnt[km] == 1:
                idx[km] = (strand, i)
    cov = {"+": [0] * L, "-": [0] * L}
    s5 = {"+": [0] * L, "-": [0] * L}
    e3 = {"+": [0] * L, "-": [0] * L}
    t3 = {"+": [0] * L, "-": [0] * L}
    nin, short, kept, ncut = 0, 0, Counter(), Counter()
    mmh = Counter()
    adapt = re.compile("AGATCGGAAG")
    polyg = re.compile("G{6,}[GN]*$")
    stream = sys.stdin
    while True:
        h = stream.readline()
        if not h:
            break
        r = stream.readline().strip().upper()
        stream.readline()
        stream.readline()
        nin += 1
        m = adapt.search(r)
        cut = m is not None
        if m:
            r = r[:m.start()]
        m = polyg.search(r)
        if m:
            r = r[:m.start()]
        n = len(r)
        if n < mn:
            short += 1
            continue
        for off in range(0, n - k + 1, k):
            hit = idx.get(r[off:off + k])
            if not hit:
                continue
            strand, p = hit
            st = p - off
            if st < 0 or st + n > L:
                break
            ref = w if strand == "+" else wr
            d = 0
            for x, y in zip(r, ref[st:st + n]):
                if x != y:
                    d += 1
                    if d > mm:
                        break
            if d > mm:
                break
            mmh[d] += 1
            kept[strand] += 1
            if strand == "+":
                a0, b0 = st, st + n - 1
                s5["+"][a0] += 1
                e3["+"][b0] += 1
                if cut:
                    t3["+"][b0] += 1
            else:
                a0, b0 = L - st - n, L - st - 1
                s5["-"][b0] += 1
                e3["-"][a0] += 1
                if cut:
                    t3["-"][a0] += 1
            ncut[strand] += cut
            c = cov[strand]
            for i in range(a0, b0 + 1):
                c[i] += 1
            break
    with open(prefix + ".cov.tsv", "w", encoding="ascii") as fh:
        fh.write("pos\tcov_p\tcov_m\ts5_p\ts5_m\te3_p\te3_m\tt3_p\tt3_m\n")
        for i in range(L):
            fh.write(f"{lo + i}\t{cov['+'][i]}\t{cov['-'][i]}\t{s5['+'][i]}\t{s5['-'][i]}\t"
                     f"{e3['+'][i]}\t{e3['-'][i]}\t{t3['+'][i]}\t{t3['-'][i]}\n")
    with open(prefix + ".summary", "w", encoding="ascii") as fh:
        fh.write(f"window {contig}:{lo}-{hi} ({L} nt), k {k}, mismatches <= {mm}, min length {mn}\n")
        fh.write(f"reads in {nin}; too short after trimming {short}\n")
        fh.write(f"kept + {kept['+']}; kept - {kept['-']}\n")
        fh.write("mismatches " + " ".join(f"{d}:{mmh[d]}" for d in sorted(mmh)) + "\n")
        fh.write(f"cut at the adapter + {ncut['+']}; - {ncut['-']}\n")
    print(f"{prefix}: in {nin}, kept +{kept['+']} -{kept['-']}, cut at adapter +{ncut['+']} -{ncut['-']}, "
          f"mismatches {dict(sorted(mmh.items()))}")


if __name__ == "__main__":
    main()
