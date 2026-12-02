#!/usr/bin/env python3
"""Read an atpB-atpE window's RNA-seq coverage (window_map.py) around y01.

Usage: profile.py <strain> <cov.tsv> [<cov.tsv> ...]   (runs of one strain are summed)

Landmarks per strain are listed below (genome positions, + strand): atpB's last
base; y01's helix 2 (its outer ends, placed by y01_strain_map.py); the
Shine-Dalgarno (SD) GGGAG-like start; atpE's start codon and last base.
A. capsulatum has no y01.

Strandedness comes from atpE's coding sequence: when one strand holds at least
80% of its reads, that strand is the RNA's (a dUTP library reads the
antisense strand); otherwise the library is unstranded and both are summed.

For a reverse-stranded library (antisense reads), a read's 5' end is where its
cDNA was primed (bounded by the RNA's 3' end, not an end itself), and a read
cut at the adapter ends at its RNA fragment's 5' end (t3, window_map v2).
For a forward-stranded one, the read's 5' end is the fragment's 5' end.

Prints mean coverage of the parts; 10-nt bins from 200 nt before to 200 nt
after the start codon, as a share of atpE's mean; and the positions where
RNA fragments' 5' ends pile up (count, share of the reads covering the base).
"""
import sys

STRAINS = {
    # atpB end, helix 2 from, helix 2 to, SD, atpE start, atpE end
    "troseus": (1843443, 1843529, 1843588, 1843596, 1843614, 1843919),
    "gwh15": (1961480, 1961558, 1961612, 1961621, 1961640, 1961945),
    "kbs83": (104619, 104695, 104749, 104758, 104777, 105094),
    "acaps": (334012, None, None, None, 334151, 334462),
}


def load(paths):
    tot, ncol = None, None
    for p in paths:
        lines = open(p, encoding="ascii").read().splitlines()
        head = lines[0].split("\t")
        ncol = len(head) - 1 if ncol is None else min(ncol, len(head) - 1)
        rows = [ln.split("\t") for ln in lines[1:]]
        if tot is None:
            tot = {int(r[0]): [int(x) for x in r[1:]] for r in rows}
        else:
            for r in rows:
                t = tot[int(r[0])]
                for k, x in enumerate(r[1:]):
                    if k < len(t):
                        t[k] += int(x)
    return tot, ncol


def main():
    strain, paths = sys.argv[1], sys.argv[2:]
    b_end, h0, h1, sd, s0, e1 = STRAINS[strain]
    d, ncol = load(paths)
    # columns: cov_p cov_m s5_p s5_m e3_p e3_m [t3_p t3_m]
    cds = range(s0, e1 + 1)
    plus = sum(d[p][0] for p in cds if p in d)
    minus = sum(d[p][1] for p in cds if p in d)
    frac = max(plus, minus) / max(1, plus + minus)
    stranded = frac >= 0.8
    sense = 0 if plus >= minus else 1
    kind = ("unstranded" if not stranded else
            "reverse-stranded (antisense reads)" if sense == 1 else "forward-stranded (sense reads)")
    print(f"{strain}: {len(paths)} run(s); atpE reads + {plus}, - {minus} ({frac:.0%} on one strand): {kind}")
    if stranded:
        cov = {p: v[sense] for p, v in d.items()}
    else:
        cov = {p: v[0] + v[1] for p, v in d.items()}
    five = None
    if stranded and sense == 1 and ncol >= 8:
        five = {p: v[7] for p, v in d.items()}           # t3_m: fragment 5' ends
    elif stranded and sense == 0:
        five = {p: v[2] for p, v in d.items()}           # s5_p: fragment 5' ends

    def mean(lo, hi):
        xs = [cov[p] for p in range(lo, hi + 1) if p in cov]
        return sum(xs) / len(xs) if xs else float("nan")

    m_cds = mean(s0, e1)
    parts = [("atpB, last 150 nt", b_end - 149, b_end)]
    if h0:
        parts += [("atpB end to y01", b_end + 1, h0 - 1), ("y01 helix 2 span", h0, h1),
                  ("y01 to start codon", h1 + 1, s0 - 1)]
    else:
        parts += [("intergenic region", b_end + 1, s0 - 1)]
    parts += [("atpE, first 100 nt", s0, s0 + 99), ("atpE, rest", s0 + 100, e1),
              ("150 nt after atpE", e1 + 1, e1 + 150)]
    for name, lo, hi in parts:
        if hi >= lo:
            m = mean(lo, hi)
            print(f"   {name:<20} {lo}-{hi} ({hi - lo + 1:>3} nt)  mean {m:8.1f}  = {m / m_cds:5.2f} of atpE")
    print("   10-nt bins from the start codon (share of atpE's mean):")
    cells = []
    for off in range(-200, 200, 10):
        p = s0 + off
        tag = ""
        for lab, x in (("atpB end", b_end), ("y01", h0), ("SD", sd), ("ATG", s0)):
            if x and p <= x < p + 10:
                tag += "<" + lab
        cells.append(f"{off:+d}:{mean(p, p + 9) / m_cds:.2f}{tag}")
    for k in range(0, len(cells), 10):
        print("     " + "  ".join(cells[k:k + 10]))
    if five is None:
        print("   RNA 5' ends: not in these files (need window_map v2 for a reverse-stranded library)")
        return
    n5 = sum(five.get(p, 0) for p in range(b_end - 150, s0 + 200))
    pk = []
    for p in range(b_end - 150, s0 + 200):
        if five.get(p, 0) >= 3:
            pk.append((five[p], five[p] / max(cov.get(p, 0), 1), p))
    pk.sort(reverse=True)
    print(f"   RNA 5' ends in {b_end - 150}-{s0 + 199}: {n5} reads; largest piles (count, share of coverage, "
          f"offset from ATG):")
    print("     " + ", ".join(f"{p} ({n}, {s:.0%}, {p - s0:+d})" for n, s, p in pk[:12]) or "     none")


if __name__ == "__main__":
    main()
