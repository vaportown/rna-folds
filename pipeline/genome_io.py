#!/usr/bin/env python3
"""Shared readers: gzipped FASTA, Prodigal GFF, and IGR extraction."""
import bisect
import gzip

COMP = str.maketrans("ACGTUNacgtunRYKMSWBDHVryk msw bdhv".replace(" ", ""),
                     "TGCAANtgcaanYRMKSWVHDByrmkswvhdb")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    """Return {contig id: sequence} (first word of each header)."""
    opener = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def read_cds(path):
    """Prodigal GFF -> {contig: sorted list of (start, end, strand)} (1-based)."""
    opener = gzip.open if path.endswith(".gz") else open
    cds = {}
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            cds.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6]))
    for v in cds.values():
        v.sort()
    return cds


class CdsIndex:
    """Fast 'how much of [a, b] is coding' lookups for one contig."""

    def __init__(self, genes):
        self.genes = genes
        self.starts = [g[0] for g in genes]
        # running max of ends lets us stop the backward scan early
        self.maxend = []
        m = 0
        for g in genes:
            m = max(m, g[1])
            self.maxend.append(m)

    def coding_bp(self, a, b):
        i = bisect.bisect_right(self.starts, b) - 1
        covered = []
        while i >= 0 and self.maxend[i] >= a:
            s, e, _ = self.genes[i]
            if e >= a:
                covered.append((max(s, a), min(e, b)))
            i -= 1
        if not covered:
            return 0
        covered.sort()
        tot, cs, ce = 0, covered[0][0], covered[0][1]
        for s, e in covered[1:]:
            if s > ce + 1:
                tot += ce - cs + 1
                cs, ce = s, e
            else:
                ce = max(ce, e)
        return tot + ce - cs + 1


def igrs(seqs, cds, min_len=50, max_len=3000):
    """Yield IGRs between consecutive CDS: (contig, start, end, type, left, right).

    type: '++' upstream of the right gene, '--' upstream of the left gene,
    '-+' divergent (upstream of both), '+-' convergent (downstream of both),
    'e+'/'e-'/'+e'/'-e' at contig ends. Coordinates are 1-based, inclusive.
    """
    for contig, seq in seqs.items():
        genes = cds.get(contig, [])
        L = len(seq)
        prev_end, prev_strand = 0, "e"
        for s, e, st in genes:
            if s - prev_end - 1 >= min_len and s - prev_end - 1 <= max_len:
                yield contig, prev_end + 1, s - 1, prev_strand + st, prev_end, s
            if e > prev_end:
                prev_end, prev_strand = e, st
        if L - prev_end >= min_len and L - prev_end <= max_len and genes:
            yield contig, prev_end + 1, L, prev_strand + "e", prev_end, L + 1
