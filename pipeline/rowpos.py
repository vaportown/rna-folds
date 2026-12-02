#!/usr/bin/env python3
"""True genome positions of a frozen lead's query-row residues.

prereg.py labels residue k of a lead's query row igr0-1+f+k*step (acc|contig|
igr0-igr1/f-t). The frozen alignments keep only match columns, so a residue of
the query genome that fell in an insert column is missing from the row, and
every label after it is one too low (prereg/README.md, erratum of 2026-11-30).
The held-out test maps frozen pairs through the same row with the same
arithmetic, so the columns it tests are right; only the genome labels are off.

  positions(pdir, lead, store) -> (labels, true positions), one per row residue
  relabel(pdir, lead, store) -> {label: true position}

Usage: rowpos.py <prereg dir> <lead> [store]   prints the residues the row skips.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402
import prereg  # noqa: E402

STORE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "genomes")
_genomes = {}


def positions(pdir, lead, store=STORE):
    leads = {r["lead"]: r for r in csv.DictReader(open(os.path.join(pdir, "leads.tsv")), delimiter="\t")}
    q = leads[lead]["query_row"]
    acc, contig, rest = q.split("|")[:3]
    span, sub = rest.split("/")
    igr0 = int(span.split("-")[0])
    f, t = (int(x) for x in sub.split("-"))
    step = 1 if t >= f else -1
    _, seqs, _ = prereg.read_sto(os.path.join(pdir, lead + ".cacofold.sto"))
    row = "".join(c for c in seqs[q] if c.isalpha()).upper().replace("U", "T")
    if acc not in _genomes:
        _genomes[acc] = genome_io.read_fasta(os.path.join(store, acc + ".fna.gz"))
    s = _genomes[acc][contig].upper()
    start = igr0 - 1 + f
    # the row is a subsequence of the genome from its first position on, in the
    # row's direction: embed it with the fewest skipped genome residues
    # (dynamic programming; the first residue must sit at the first position)
    n = len(row) + 12
    gseq = []
    for m in range(n):
        p = start + m * step
        b = s[p - 1] if 1 <= p <= len(s) else "N"
        gseq.append(b if step > 0 else genome_io.revcomp(b))
    INF = 10 ** 9
    labels = [start + k * step for k in range(len(row))]
    # cost[k][j]: residues 0..k placed, residue k at genome index j
    cost = [[INF] * n for _ in range(len(row))]
    back = [[-1] * n for _ in range(len(row))]
    if gseq[0] == row[0]:
        cost[0][0] = 0
    for k in range(1, len(row)):
        best, arg = INF, -1          # min over j' < j of cost[k-1][j'] - j'
        for j in range(n):
            if j >= 1 and cost[k - 1][j - 1] < INF and cost[k - 1][j - 1] - (j - 1) < best:
                best, arg = cost[k - 1][j - 1] - (j - 1), j - 1
            if gseq[j] == row[k] and best < INF:
                cost[k][j] = best + j - 1
                back[k][j] = arg
    j = min(range(n), key=lambda x: (cost[-1][x], x))
    if cost[-1][j] >= INF:
        raise SystemExit(f"{lead}: the query row is not a subsequence of the genome")
    idx = [0] * len(row)
    for k in range(len(row) - 1, -1, -1):
        idx[k] = j
        j = back[k][j]
    true = [start + m * step for m in idx]
    return labels, true


def relabel(pdir, lead, store=STORE):
    labels, true = positions(pdir, lead, store)
    return dict(zip(labels, true))


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    labels, true = positions(sys.argv[1], sys.argv[2], *(sys.argv[3:4] or [STORE]))
    step = 1 if len(true) < 2 or true[1] > true[0] else -1
    skipped = [p for a, b in zip(true, true[1:]) for p in range(a + step, b, step)]
    first = next((lab for lab, tr in zip(labels, true) if lab != tr), None)
    print(f"{sys.argv[2]}: {len(true)} residues; genome positions the row skips: "
          f"{skipped or 'none'}; labels wrong from {first if first is not None else '-'} on")


if __name__ == "__main__":
    main()
