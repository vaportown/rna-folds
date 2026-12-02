#!/usr/bin/env python3
"""Read Termitidicoccus mucosus RNA-seq coverage (window_map.py) around y14.

Usage: y14_profile.py <cov.tsv> [<cov.tsv> ...]   (all files summed; give both
       mates of each run, mapped as separate streams)

Genome: GCF_038725785.1, NZ_CP109796.1, + strand. Landmarks below come from the
RefSeq/Prodigal CDS table and from y14's round-1 structure alignment
(refine r1.full.sto), which places y14's helices in this genome.

Strandedness: each file is judged on rplJ + rplL. When one strand holds at least
80% of its reads, that file is stranded; its reads on the genes' strand are
"sense" and the others "antisense". Otherwise both strands count as sense.

Read 5' ends, for an RNA on the + strand, in this dUTP library (mate 1
antisense, mate 2 sense): a + strand read (mate 2) starts where its cDNA ended,
at the fragment's 5' end or where reverse transcriptase stopped (s5_p). A
- strand read (mate 1) starts where its random primer bound (s5_m), which says
little about the RNA. Most fragment 5' ends are fragmentation sites; a real RNA
5' end (a transcription start, a processing cut) shows as a pile of + read 5'
ends at one nucleotide well above its neighbours, and so does a strong stop of
reverse transcriptase.

Prints: strandedness per file; mean sense coverage of the parts as a share of
rplL's; 10-nt bins from 300 nt before to 150 nt after rplL's start codon; and
the largest piles of + and - read 5' ends in rplJ's last 200 nt through
rplL's first 100, each with its count, its share of the coverage there and its
ratio to the mean count of positions 3-40 nt away on both sides. The same
ratio over rplJ's and rplL's coding sequences gives the background.
"""
import sys

CONTIG_NOTE = "NZ_CP109796.1"
RPLK = (5791706, 5792131)
RPLA = (5792208, 5792903)
RPLJ = (5792918, 5793424)
RPLL = (5793591, 5793971)
RPOB0 = 5794186
Y14 = {"helix 1 outer 5'": (5793516, 5793517), "helix 1 5'": (5793522, 5793526),
       "helix 2": (5793527, 5793538), "J2/3 UUAAAC": (5793539, 5793544),
       "helix 3 region": (5793545, 5793566), "J3/1 G": (5793567, 5793567),
       "helix 1 3'": (5793568, 5793572), "helix 1 outer 3'": (5793576, 5793577),
       "SD AGGAG": (5793580, 5793584)}


def load(path):
    rows = open(path, encoding="ascii").read().splitlines()[1:]
    return {int(r.split("\t")[0]): [int(x) for x in r.split("\t")[1:]] for r in rows}


def main():
    files = sys.argv[1:]
    nt = None
    if "--nt" in files:
        i = files.index("--nt")
        nt = tuple(int(x) for x in files[i + 1].split("-"))
        del files[i:i + 2]
    sense, anti, five, three = {}, {}, {}, {}
    genes = list(range(RPLJ[0], RPLJ[1] + 1)) + list(range(RPLL[0], RPLL[1] + 1))
    for f in files:
        d = load(f)
        plus = sum(d[p][0] for p in genes if p in d)
        minus = sum(d[p][1] for p in genes if p in d)
        share = max(plus, minus) / max(1, plus + minus)
        stranded = share >= 0.8
        kind = ("unstranded" if not stranded else "sense reads (+)" if plus >= minus else
                "antisense reads (-)")
        print(f"{f}: rplJ+rplL read bases + {plus}, - {minus} ({share:.1%} on one strand): {kind}")
        for p, v in d.items():
            if stranded:
                s, a = (v[0], v[1]) if plus >= minus else (v[1], v[0])
            else:
                s, a = v[0] + v[1], 0
            sense[p] = sense.get(p, 0) + s
            anti[p] = anti.get(p, 0) + a
            five[p] = five.get(p, 0) + v[2]
            three[p] = three.get(p, 0) + v[3]

    def mean(dd, lo, hi):
        xs = [dd[p] for p in range(lo, hi + 1) if p in dd]
        return sum(xs) / len(xs) if xs else float("nan")

    ref = mean(sense, *RPLL)
    print(f"\nsense coverage as a share of rplL's mean ({ref:.1f}); antisense beside it")
    parts = [("rplK", *RPLK), ("rplA", *RPLA), ("rplA-rplJ spacer", RPLA[1] + 1, RPLJ[0] - 1),
             ("rplJ", *RPLJ), ("rplJ, last 150 nt", RPLJ[1] - 149, RPLJ[1]),
             ("rplJ end to y14", RPLJ[1] + 1, 5793515), ("y14, 5516-5577", 5793516, 5793577),
             ("y14 to start codon", 5793578, RPLL[0] - 1), ("rplL, first 100 nt", RPLL[0], RPLL[0] + 99),
             ("rplL, rest", RPLL[0] + 100, RPLL[1]), ("rplL-rpoB spacer", RPLL[1] + 1, RPOB0 - 1),
             ("rpoB, first 300 nt", RPOB0, RPOB0 + 299)]
    for name, lo, hi in parts:
        m, a = mean(sense, lo, hi), mean(anti, lo, hi)
        print(f"   {name:<20} {lo}-{hi} ({hi - lo + 1:>4} nt)  sense {m:8.1f} = {m / ref:5.2f}   "
              f"antisense {a:6.1f}")
    s0 = RPLL[0]
    print("   10-nt bins of sense coverage from rplL's start codon (share of rplL's mean):")
    marks = [("rplJ end", RPLJ[1]), ("y14", 5793516), ("h2", 5793527), ("J2/3", 5793539), ("h3", 5793545),
             ("h1'", 5793568), ("SD", 5793580), ("ATG", s0)]
    cells = []
    for off in range(-300, 150, 10):
        p = s0 + off
        tag = "".join("<" + lab for lab, x in marks if p <= x < p + 10)
        cells.append(f"{off:+d}:{mean(sense, p, p + 9) / ref:.2f}{tag}")
    for k in range(0, len(cells), 9):
        print("     " + "  ".join(cells[k:k + 9]))

    def ratio(dd, p):
        side = [dd.get(q, 0) for q in list(range(p - 40, p - 2)) + list(range(p + 3, p + 41))]
        return dd.get(p, 0) / max(sum(side) / len(side), 0.5)

    for label, dd in (("fragment 5' ends or RT stops (+ reads' 5' ends)", five),
                      ("random-primer sites (- reads' 5' ends)", three)):
        bkg = sorted(ratio(dd, p) for p in genes if RPLJ[0] + 40 <= p <= RPLJ[1] - 40 or RPLL[0] + 40 <= p <= RPLL[1] - 40)
        q99, q999 = bkg[int(0.99 * (len(bkg) - 1))], bkg[int(0.999 * (len(bkg) - 1))]
        lo, hi = RPLJ[1] - 199, RPLL[0] + 99
        n = sum(dd.get(p, 0) for p in range(lo, hi + 1))
        pk = sorted(((dd.get(p, 0), ratio(dd, p), p) for p in range(lo, hi + 1) if dd.get(p, 0) >= 3),
                    key=lambda x: -x[1])
        print(f"\n   {label} in {lo}-{hi}: {n}; in the coding background the ratio to neighbours is "
              f"{q99:.1f} at the 99th percentile, {q999:.1f} at the 99.9th")
        print("     largest piles (position, offset from ATG: count, share of sense coverage, ratio to neighbours):")
        for c, r, p in pk[:12]:
            where = next((lab for lab, (a, b) in Y14.items() if a <= p <= b), "")
            print(f"     {p} ({p - s0:+d}): {c}, {c / max(sense.get(p, 0), 1):.0%}, x{r:.1f} {where}")
    if nt:
        print(f"\n   per nucleotide, {nt[0]}-{nt[1]}: position (offset from ATG), sense coverage, + read 5' ends "
              f"(fragment 5' ends or RT stops), - read 5' ends (random-primer sites)")
        for p in range(nt[0], nt[1] + 1):
            print(f"     {p} ({p - s0:+d}) {sense.get(p, 0):>6} {five.get(p, 0):>4} {three.get(p, 0):>4} "
                  + "#" * (five.get(p, 0) // 4))


if __name__ == "__main__":
    main()
