#!/usr/bin/env python3
"""Where RNAs end around the q00303 hairpin in Sulfolobus acidocaldarius DSM 639,
from Dar et al. 2016's Term-seq reads (run_dar2016.sh maps them).

Read 1 of a Term-seq pair is the reverse complement of an RNA, starting at its
3' end. So an RNA's 3' end is read 1's 5'-most aligned base, on the strand
opposite read 1's. Read 1s whose 5' end was soft-clipped are kept apart:
clipped by 1-3 nt (as tRNAs' added CCA is) or by more (left out). Only
alignments with MAPQ >= 10 that are neither secondary nor supplementary count.

Fragments of proper pairs run from that 3' end back to read 2's 5' end, so
their coverage shows the last 100-300 nt of each RNA that ends nearby.

Usage: analyze_dar2016.py <dar2016 dir> <samtools> <gff.gz> <out dir> [libs, comma-separated]
Writes report.txt, ends_window.tsv, coverage_window.tsv and gene_end_peaks.tsv.
"""
import collections
import gzip
import os
import re
import subprocess
import sys

W, SAMTOOLS, GFF, OUT = sys.argv[1:5]
LIBS = sys.argv[5].split(",") if len(sys.argv) > 5 else ["s_acido_1", "s_acido_2", "s_acido_3"]
CHROM = "NC_007181.1"
WIN = (754800, 755900)
HAIRPIN = (755464, 755509)  # + strand: first and last paired base of the frozen structure (17 pairs) in this row
ROW = (755444, 755530)      # the frozen alignment row, positions 10-96 of 755,435-755,626
URUN = (755519, 755522)     # TTTT on the + strand, 10 nt after the hairpin
FEATURES = [  # name, start, end, strand (NCBI annotation of NC_007181.1)
    ("Saci_0942 (aCcr1)", 754815, 754991, "-"),
    ("Saci_0943 (DFR86_RS14875 homolog)", 755140, 755454, "+"),
    ("hairpin", HAIRPIN[0], HAIRPIN[1], "+"),
    ("U-run", URUN[0], URUN[1], "+"),
    ("Saci_0944 (Lrp/AsnC)", 755607, 755834, "-"),
    ("Saci_0945 (ABC permease)", 755871, 757052, "-"),
]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
COMP = str.maketrans("ACGTN", "TGCAN")


def genome():
    seq = []
    with open(os.path.join(W, "ref", "saci.fna"), encoding="ascii") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def rna_context(g, pos, strand, up=20, down=6):
    """RNA-strand sequence ending at pos (lower case after it), 1-based."""
    if strand == "+":
        s = g[pos - up:pos] + g[pos:pos + down].lower()
    else:
        s = (g[pos - 1:pos - 1 + up][::-1].translate(COMP)) + g[pos - 1 - down:pos - 1][::-1].translate(COMP).lower()
    return s.replace("T", "U").replace("t", "u")


def where(pos, strand):
    out = []
    for name, a, b, s in FEATURES:
        if a <= pos <= b:
            k = pos - a + 1 if s == "+" else b - pos + 1
            out.append(f"{name} nt {k}/{b - a + 1} ({s})")
    for name, a, b, s in FEATURES:
        if name in ("hairpin", "U-run"):
            continue
        stop = b if s == "+" else a
        d = (pos - stop) if s == "+" else (stop - pos)
        if s == strand and 0 < d <= 400:
            out.append(f"{d} nt after {name.split()[0]}'s stop")
    return "; ".join(out) or "-"


def reads(lib, region=None, flags=("-F", "0x904", "-f", "0x40", "-q", "10")):
    cmd = [SAMTOOLS, "view", *flags, os.path.join(W, "map", lib + ".bam")]
    if region:
        cmd.append(region)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        f = line.split("\t", 10)
        flag, pos, cigar, tlen = int(f[1]), int(f[3]), f[5], int(f[8])
        ops = CIG.findall(cigar)
        span = sum(int(n) for n, o in ops if o in "MDN=X")
        if flag & 16:
            strand, end3, clip5 = "+", pos + span - 1, int(ops[-1][0]) if ops[-1][1] == "S" else 0
        else:
            strand, end3, clip5 = "-", pos, int(ops[0][0]) if ops[0][1] == "S" else 0
        yield strand, end3, clip5, flag, pos, span, tlen
    if p.wait() != 0:
        sys.exit(f"samtools view failed for {lib}")


def gff_features():
    genes, trnas = [], []
    with gzip.open(GFF, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != CHROM:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            a, b, s = int(f[3]), int(f[4]), f[6]
            if f[2] == "CDS":
                genes.append((attrs.get("locus_tag", "?"), a, b, s))
            elif f[2] == "tRNA":
                trnas.append((attrs.get("locus_tag", attrs.get("ID", "?")), a, b, s))
    return genes, trnas


def main():
    os.makedirs(OUT, exist_ok=True)
    g = genome()
    genes, trnas = gff_features()
    rep = []
    say = rep.append
    ends = {lib: collections.Counter() for lib in LIBS}       # (strand, pos) -> exact 5' ends
    ends_c = {lib: collections.Counter() for lib in LIBS}     # clipped 1-3 nt
    total = {}
    for lib in LIBS:
        n = 0
        for strand, end3, clip5, *_ in reads(lib):
            n += 1
            if clip5 == 0:
                ends[lib][(strand, end3)] += 1
            elif clip5 <= 3:
                ends_c[lib][(strand, end3)] += 1
        total[lib] = n
    say("Dar et al. 2016 Term-seq, Sulfolobus acidocaldarius DSM 639 (ENA PRJEB14292), mapped to NC_007181.1")
    for lib in LIBS:
        say(f"  {lib}: {total[lib]:,} read 1s with MAPQ >= 10; {sum(ends[lib].values()):,} with an unclipped 5' end, {sum(ends_c[lib].values()):,} clipped 1-3 nt")

    # Calibration: read 1's 5' ends at tRNA 3' ends, on the strand opposite read 1 (A) or on read 1's own (B).
    say("")
    say("Calibration at tRNA 3' ends (read 1 5' ends within 3 nt, unclipped + clipped 1-3 nt, all libraries):")
    a_hits = b_hits = 0
    off_u, off_c = collections.Counter(), collections.Counter()  # offset along the tRNA: + = past its annotated end
    for name, a, b, s in trnas:
        end = b if s == "+" else a
        opp = "-" if s == "+" else "+"
        for lib in LIBS:
            for d in range(-3, 4):
                a_hits += ends[lib][(s, end + d)] + ends_c[lib][(s, end + d)]
                b_hits += ends[lib][(opp, end + d)] + ends_c[lib][(opp, end + d)]
                k = d if s == "+" else -d
                off_u[k] += ends[lib][(s, end + d)]
                off_c[k] += ends_c[lib][(s, end + d)]
    say(f"  {len(trnas)} tRNAs: {a_hits:,} ends on the tRNA's strand as read (A), {b_hits:,} on the other strand (B)")
    say("  A by offset from the annotated end (- inside the tRNA, + past it), unclipped [clipped 1-3 nt]: "
        + ", ".join(f"{k:+d}: {off_u[k]:,} [{off_c[k]:,}]" for k in range(-3, 4)))

    # Each protein-coding gene's strongest 3' end from 50 nt before its stop to 300 nt after, on its strand.
    pooled = collections.Counter()
    for lib in LIBS:
        pooled.update(ends[lib])
    peaks = []
    for name, a, b, s in genes:
        stop = b if s == "+" else a
        best, bpos = 0, None
        for d in range(-50, 301):
            p = stop + d if s == "+" else stop - d
            c = pooled[(s, p)]
            if c > best:
                best, bpos = c, p
        peaks.append((name, s, stop, bpos, best))
    with open(os.path.join(OUT, "gene_end_peaks.tsv"), "w", encoding="utf-8") as fh:
        fh.write("locus_tag\tstrand\tstop_end\tpeak_pos\tpeak_reads_pooled\n")
        for r in peaks:
            fh.write("\t".join(str(x) for x in r) + "\n")
    counts = sorted(p[4] for p in peaks)
    q = lambda f: counts[min(len(counts) - 1, int(f * len(counts)))]
    say("")
    say(f"Strongest 3' end within -50..+300 nt of each of {len(peaks)} protein-coding genes' stops (pooled reads):")
    say(f"  quartiles {q(0.25)}, {q(0.5)}, {q(0.75)}; 90th percentile {q(0.9)}; genes with 0: {sum(1 for c in counts if c == 0)}")
    for tag in ("SACI_RS04505", "SACI_RS04510", "SACI_RS04500", "SACI_RS04495"):
        for name, s, stop, bpos, best in peaks:
            if name == tag:
                rank = sum(1 for c in counts if c < best)
                say(f"  {tag}: {best} reads at {bpos} ({s}); above {rank} of {len(counts)} genes")

    # The question asked: Saci_0943's strand, ends before the hairpin against ends after the U-run.
    bins = [
        ("inside Saci_0943", 755140, 755454),
        ("after its stop, before the hairpin", 755455, HAIRPIN[0] - 1),
        ("inside the hairpin's paired span", HAIRPIN[0], HAIRPIN[1]),
        ("between the hairpin and the U-run", HAIRPIN[1] + 1, URUN[0] - 1),
        ("in the U-run", URUN[0], URUN[1]),
        ("after the U-run, up to Saci_0944's stop", URUN[1] + 1, 755606),
        ("further on, across Saci_0944", 755607, 755834),
    ]
    say("")
    say("Read 3' ends on Saci_0943's strand (+), per library: unclipped [5' clipped 1-3 nt]")
    with open(os.path.join(OUT, "bins_plus.tsv"), "w", encoding="utf-8") as fh:
        fh.write("bin\tstart\tend\t" + "\t".join(f"{l}\t{l}_clip1to3" for l in LIBS) + "\n")
        for label, a, b in bins:
            per = [(sum(ends[lib][("+", x)] for x in range(a, b + 1)), sum(ends_c[lib][("+", x)] for x in range(a, b + 1))) for lib in LIBS]
            fh.write(f"{label}\t{a}\t{b}\t" + "\t".join(f"{x}\t{y}" for x, y in per) + "\n")
            say(f"  {a:,}-{b:,} {label}: " + ", ".join(f"{lib} {x} [{y}]" for lib, (x, y) in zip(LIBS, per)))
    per = [(sum(ends[lib][("-", x)] for x in range(755455, 755607)), sum(ends_c[lib][("-", x)] for x in range(755455, 755607))) for lib in LIBS]
    say("  For comparison, the other strand (Saci_0944's), 755,455-755,606: " + ", ".join(f"{lib} {x} [{y}]" for lib, (x, y) in zip(LIBS, per)))
    say("")
    say("Every + strand end from 755,140 to 755,700 (unclipped [clipped] per library):")
    for x in range(755140, 755701):
        per = [(ends[lib][("+", x)], ends_c[lib][("+", x)]) for lib in LIBS]
        if sum(a + b for a, b in per):
            say(f"  + {x:,}  " + " ".join(f"{a}[{b}]" for a, b in per) + f"  {rna_context(g, x, '+')}  {where(x, '+')}")

    # The window: every 3' end with >= 2 reads pooled.
    say("")
    say(f"3' ends in {CHROM}:{WIN[0]:,}-{WIN[1]:,} with >= 2 reads (unclipped; clipped 1-3 nt in brackets), per library:")
    rows = []
    keys = set()
    for lib in LIBS:
        for (s, p), c in list(ends[lib].items()) + list(ends_c[lib].items()):
            if WIN[0] <= p <= WIN[1]:
                keys.add((s, p))
    for s, p in sorted(keys, key=lambda k: (k[0], k[1])):
        per = [(ends[lib][(s, p)], ends_c[lib][(s, p)]) for lib in LIBS]
        tot = sum(x + y for x, y in per)
        if tot < 2:
            continue
        rows.append((s, p, per, tot))
    with open(os.path.join(OUT, "ends_window.tsv"), "w", encoding="utf-8") as fh:
        fh.write("strand\tpos\t" + "\t".join(f"{l}\t{l}_clip1to3" for l in LIBS) + "\ttotal\twhere\trna_context\n")
        for s, p, per, tot in rows:
            fh.write(f"{s}\t{p}\t" + "\t".join(f"{x}\t{y}" for x, y in per) + f"\t{tot}\t{where(p, s)}\t{rna_context(g, p, s)}\n")
    for s, p, per, tot in rows:
        libs = " ".join(f"{x}[{y}]" for x, y in per)
        say(f"  {s} {p:,}  {libs:<22} total {tot:<5} {rna_context(g, p, s)}  {where(p, s)}")

    # Fragment coverage per strand over the window, from proper pairs.
    cov = {"+": collections.Counter(), "-": collections.Counter()}
    span_hp = collections.Counter()
    region = f"{CHROM}:{WIN[0] - 1000}-{WIN[1] + 1000}"
    for lib in LIBS:
        for strand, end3, clip5, flag, pos, span, tlen in reads(lib, region, ("-F", "0x904", "-f", "0x42", "-q", "10")):
            if clip5 > 3 or tlen == 0:
                continue
            if strand == "+":
                a, b = end3 - abs(tlen) + 1, end3
            else:
                a, b = pos, pos + abs(tlen) - 1
            if b < WIN[0] or a > WIN[1]:
                continue
            for x in range(max(a, WIN[0]), min(b, WIN[1]) + 1):
                cov[strand][x] += 1
            if strand == "+":
                if a <= HAIRPIN[0] and b >= HAIRPIN[1]:
                    span_hp["+ spans the whole hairpin"] += 1
                elif a <= HAIRPIN[0] and HAIRPIN[0] <= b < HAIRPIN[1]:
                    span_hp["+ enters the hairpin from the gene and ends inside it"] += 1
                elif b < HAIRPIN[0] and b >= HAIRPIN[0] - 150:
                    span_hp["+ ends within 150 nt before the hairpin"] += 1
            else:
                if a <= HAIRPIN[0] and b >= HAIRPIN[1]:
                    span_hp["- spans the whole hairpin's reverse complement"] += 1
    with open(os.path.join(OUT, "coverage_window.tsv"), "w", encoding="utf-8") as fh:
        fh.write("pos\tplus_fragments\tminus_fragments\n")
        for x in range(WIN[0], WIN[1] + 1):
            fh.write(f"{x}\t{cov['+'][x]}\t{cov['-'][x]}\n")
    say("")
    say("Fragment coverage (proper pairs, all libraries), mean per 20-nt bin; + is Saci_0943's strand:")
    for x in range(WIN[0], WIN[1] + 1, 20):
        pl = sum(cov["+"][y] for y in range(x, x + 20)) / 20
        mi = sum(cov["-"][y] for y in range(x, x + 20)) / 20
        mark = where(x + 10, "+")
        say(f"  {x:,}-{x + 19:,}  + {pl:7.1f}   - {mi:7.1f}   {mark}")
    say("")
    say("Fragments against the hairpin (paired span 755,464-755,509):")
    for k, v in sorted(span_hp.items()):
        say(f"  {k}: {v}")
    open(os.path.join(OUT, "report.txt"), "w", encoding="utf-8").write("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
