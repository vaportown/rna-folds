#!/usr/bin/env python3
"""Post hoc, 2026-12-01: does a U-run follow the stem of y24 q00303 (the
Acidianus hairpin) in its copies?

Why: Term-seq reads of Sulfolobus acidocaldarius (Dar et al. 2016, ENA
PRJEB14292; results/archaea_q00303/dar2016) put the 3' ends of Saci_0943's RNA
at the stem's base and in a UUUU 10-13 nt after the stem. The tail test of
archaea_q00303_heldout.py read only the 8 nt after the stem, so it could not
see that run. This reads each copy's genome after the stem, for the 32 frozen
sequences and the 26 held-out ones.

Fixed before the result was read: a copy has a U-run when TTTT (UUUU in the
RNA) lies within the 12 nt at +9..+20, where +1 is the first nucleotide after
the alignment's last paired column, as in the tail test (in S. acidocaldarius
+1 is 755,510 and the UUUU is +10..+13). Chance: for the copy's genome, the
share of 12-nt windows of intergenic sequence (outside Prodigal's CDS on
either strand, read on both strands) that hold TTTT. The expected number of
copies with a U-run is the sum of those shares, and the chance of the observed
number or more comes from the Poisson-binomial distribution. Relatives share
sequence by descent, so the copies are not independent and that chance is
optimistic.

Where the stem ends in the genome: 28 of the 58 alignment rows hold 1-14 fewer
residues than their named ranges, so counting residues from a range's start
lands short. Instead each row's residues are embedded in the genome over its
range as a subsequence; the earliest and the latest embedding bound where the
residue at the last paired column (or the last one before it) can sit. +1 is
the genome nucleotide after it, whether or not the file kept that residue. A
row that is not a subsequence of its range is reported and left out, and so
is a copy whose verdict differs between the places its stem end can sit.
The tail test's 8 nt skipped the residues a file left out, so where those fall
within +1..+8 its 8-mer and the genome's differ; such rows are counted.

Disclosure: a first run counted residues from each range's start, placed those
28 rows' stem ends short, and failed the +1..+8 check on all 28. Its counts
(TTTT within +9..+20 in 7 of 58, 6.2 expected) were seen before this fix. The
definition above did not change.

Writes <out dir>/copies.tsv (one row per copy) and <out dir>/summary.txt.
Usage: archaea_q00303_tail.py <frozen.sto> <test.sto> <genomes dir> <out dir>
"""
import collections
import gzip
import os
import re
import sys

W, RUN = 12, "TTTT"
COMP = str.maketrans("ACGTN", "TGCAN")
NAME = re.compile(r"^([^|]+)\|([^|]+)\|(\d+)-(\d+)(?:/(\d+)-(\d+))?$")


def rc(s):
    return s.translate(COMP)[::-1]


def read_sto(path):
    seqs, ss, order = {}, "", []
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC") and ln.split()[1] == "SS_cons":
            ss += ln.split()[2]
        elif ln.strip() and not ln.startswith(("#", "//")):
            name, s = ln.split()[:2]
            if name not in seqs:
                order.append(name)
            seqs[name] = seqs.get(name, "") + s.upper().replace("U", "T")
    return [(n, seqs[n]) for n in order], ss


def locate(name):
    """Genome accession, contig, and the genome positions of the first and the
    last aligned residue (first > last on the minus strand)."""
    acc, contig, a, b, c, d = NAME.match(name).groups()
    a, b = int(a), int(b)
    if c is None:
        return acc, contig, a, b
    if a > b:
        sys.exit(f"{name}: a reversed segment with a sub-range is not handled")
    return acc, contig, a + int(c) - 1, a + int(d) - 1


def read_fasta_gz(path):
    seqs, desc, name, buf = {}, {}, None, []
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = ln[1:].split()[0], []
                desc[name] = ln[1:].strip().partition(" ")[2].split(",")[0]
            else:
                buf.append(ln.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs, desc


def cds_intervals(path):
    out = collections.defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if not ln.startswith("#") and len(f) >= 5 and f[2] == "CDS":
                out[f[0]].append((int(f[3]), int(f[4])))
    return out


def windows_with(seg, motif):
    """How many 12-nt windows of seg hold motif (4 nt)."""
    n, lo0, hi0, last = 0, None, None, len(seg) - W
    for m in re.finditer(f"(?={motif})", seg):
        lo, hi = max(0, m.start() - (W - len(motif))), min(m.start(), last)
        if lo > hi:
            continue
        if hi0 is not None and lo <= hi0 + 1:
            hi0 = max(hi0, hi)
        else:
            if hi0 is not None:
                n += hi0 - lo0 + 1
            lo0, hi0 = lo, hi
    if hi0 is not None:
        n += hi0 - lo0 + 1
    return n


def chance(genome, cds):
    """Share of intergenic 12-nt windows, both strands, holding TTTT."""
    total = hits = 0
    for contig, seq in genome.items():
        pos = 1
        for s, e in sorted(cds.get(contig, [])) + [(len(seq) + 1, len(seq) + 1)]:
            if s > pos:
                seg = seq[pos - 1:s - 1]
                if len(seg) >= W:
                    total += 2 * (len(seg) - W + 1)
                    hits += windows_with(seg, RUN) + windows_with(seg, rc(RUN))
            pos = max(pos, e + 1)
    return hits / total if total else float("nan")


def tail_at_least(ps, k):
    dist = [1.0]
    for p in ps:
        new = [0.0] * (len(dist) + 1)
        for i, q in enumerate(dist):
            new[i] += q * (1 - p)
            new[i + 1] += q * p
        dist = new
    return sum(dist[k:])


def embed(res, span):
    """Earliest and latest index in span of each residue of res, over the ways
    res sits in span as a subsequence; None if it does not."""
    left, p = [], 0
    for ch in res:
        while p < len(span) and span[p] != ch:
            p += 1
        if p == len(span):
            return None
        left.append(p)
        p += 1
    right, q = [0] * len(res), len(span) - 1
    for i in range(len(res) - 1, -1, -1):
        while span[q] != res[i]:
            q -= 1
        right[i] = q
        q -= 1
    return left, right


def after(seq, first, strand, k):
    """30 nt after span index k of a span whose index 0 is genome position first."""
    if strand == "+":
        pos = first + k + 1
        return pos, seq[pos - 1:pos - 1 + 30]
    pos = first - k - 1
    return pos, rc(seq[max(0, pos - 30):pos])


def main():
    frozen, test, gdir, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    cache, rows, bad, notes = {}, [], [], collections.Counter()
    for group, path in (("frozen", frozen), ("held-out", test)):
        seqs, ss = read_sto(path)
        j = max(k for k, ch in enumerate(ss) if ch in ">)]}")
        for name, s in seqs:
            acc, contig, first, last = locate(name)
            if acc not in cache:
                g, desc = read_fasta_gz(os.path.join(gdir, acc + ".fna.gz"))
                cache[acc] = (g, desc, chance(g, cds_intervals(os.path.join(gdir, acc + ".gff.gz"))))
            g, desc, p = cache[acc]
            seq = g[contig]
            strand = "+" if first <= last else "-"
            span = seq[first - 1:last] if strand == "+" else rc(seq[last - 1:first])
            cols = [k for k, ch in enumerate(s) if ch.isalpha()]
            res = "".join(s[k] for k in cols)
            e = embed(res, span)
            if e is None:
                bad.append(f"{name}: the row is not a subsequence of the genome over its range")
                continue
            ij = max(i for i, k in enumerate(cols) if k <= j)
            lo, hi = e[0][ij], e[1][ij]
            plus1, down = after(seq, first, strand, lo)
            # every x in [lo, hi] holding the residue is a valid place for it
            verdicts = {int(RUN in after(seq, first, strand, x)[1][8:20])
                        for x in range(lo, hi + 1) if span[x] == res[ij]}
            tail_aln = "".join(s[k] for k in cols[ij + 1:ij + 9])
            missing = len(span) - len(res)
            notes["rows missing residues"] += missing > 0
            notes["stem end not unique"] += lo != hi
            notes["tail test's 8 nt differ from the genome's +1..+8"] += len(tail_aln) == 8 and down[:8] != tail_aln
            if len(verdicts) > 1:
                bad.append(f"{name}: the verdict depends on where the stem ends ({lo} or {hi})")
                continue
            i = down.find(RUN)
            rows.append({"group": group, "copy": name, "strand": strand, "plus1": plus1,
                         "missing_in_file": missing, "stem_end_unique": int(lo == hi),
                         "after_stem_1_30": down, "first_TTTT": i + 1 if i >= 0 else "",
                         "urun_9_20": int(RUN in down[8:20]) if len(down) >= 20 else "",
                         "u4_in_1_8": int(down[:8].count("T") >= 4), "chance": round(p, 4),
                         "organism": desc[contig]})
    with open(os.path.join(out, "copies.tsv"), "w", encoding="utf-8") as fh:
        keys = list(rows[0])
        fh.write("\t".join(keys) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[k]) for k in keys) + "\n")
    ok = [x for x in rows if x["urun_9_20"] != ""]
    k = sum(x["urun_9_20"] for x in ok)
    ps = [x["chance"] for x in ok]
    lines = [f"{len(rows)} copies ({sum(x['group'] == 'frozen' for x in rows)} frozen, "
             f"{sum(x['group'] == 'held-out' for x in rows)} held-out) in {len(cache)} genomes",
             f"left out: {len(bad)}" + "".join(f"\n  {b}" for b in bad),
             "; ".join(f"{k}: {v}" for k, v in notes.items()),
             "check, S. acidocaldarius (Term-seq: stem base 755,510, UUUU at +10): "
             + "; ".join(f"+1 at {x['plus1']:,}, first TTTT at +{x['first_TTTT']}"
                         for x in rows if "|NC_007181.1|" in x["copy"]),
             f"4 or more U in +1..+8 (the tail test): {sum(x['u4_in_1_8'] for x in rows)}",
             f"TTTT within +9..+20: {k} of {len(ok)} "
             + ", ".join(f"({sum(x['urun_9_20'] for x in ok if x['group'] == gr)} of "
                         f"{sum(x['group'] == gr for x in ok)} {gr})" for gr in ("frozen", "held-out")),
             "  " + "\n  ".join(f"{x['group']}\t{x['copy'].split('|')[0]}\t{x['organism']}\tTTTT at "
                               f"+{x['after_stem_1_30'].find(RUN, 8) + 1}\tchance {x['chance']}"
                               for x in ok if x["urun_9_20"]),
             f"chance per copy (intergenic 12-nt windows holding TTTT): min {min(ps):.3f}, "
             f"median {sorted(ps)[len(ps) // 2]:.3f}, max {max(ps):.3f}; expected {sum(ps):.1f} of {len(ok)}",
             f"P(>= {k} by chance, Poisson-binomial, copies taken as independent): {tail_at_least(ps, k):.2e}",
             "first TTTT after the stem, by offset (+1..+30; none = no TTTT in the 30 nt): "
             + ", ".join(f"+{o}: {n}" for o, n in sorted(collections.Counter(
                 x["first_TTTT"] for x in rows if x["first_TTTT"] != "").items()))
             + f", none: {sum(1 for x in rows if x['first_TTTT'] == '')}",
             "commonest +1..+20 (frozen and held-out):"]
    for t, n in collections.Counter(x["after_stem_1_30"][:20] for x in rows).most_common(8):
        lines.append(f"  {t} {n}")
    with open(os.path.join(out, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
