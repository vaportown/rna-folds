#!/usr/bin/env python3
"""Archaea wave 1: where each homolog of y24's archaea candidate q00303_623013_623118_f sits
relative to its downstream gene in the "reverse" orientation (the one whose
downstream genes all fall in one cluster, the aCcr1 family), 2026-12-01.

Usage: archaea_q00303_context.py <repo>
For each hit of the last round (r2.fa): genus, distance from the hit's end to
the downstream CDS start on the reverse strand (exp_context.py's rule, 40 nt
inside to 500 nt past), and the CDSs of either strand between them.
"""
import csv, gzip, os, re, sys
repo = sys.argv[1]
sys.path.insert(0, os.path.join(repo, "pipeline"))
import genome_io  # noqa: E402
Y = os.path.join(repo, "data/yield")
q = os.path.join(Y, "y24-Acidianus_sulfidivorans_JP7")
seg = "q00303_623013_623118_f"
HIT = re.compile(r"^(?P<acc>[^|]+)\|(?P<contig>[^|]+)\|(?P<A>\d+)-(?P<B>\d+)/(?P<f>\d+)-(?P<t>\d+)$")
genus = {}
with open(os.path.join(Y, "tax.tsv"), encoding="utf-8") as fh:
    for row in csv.reader(fh, delimiter="\t"):
        if len(row) >= 2:
            g = [x for x in row[1].split(";") if x.startswith("g__")]
            genus[row[0]] = g[0][3:] if g else "?"
hits = []
with open(os.path.join(q, "exp_archaea", seg, "r2.fa"), encoding="ascii") as fh:
    for line in fh:
        if line.startswith(">"):
            m = HIT.match(line[1:].split()[0])
            a0 = int(m["A"])
            hits.append((m["acc"], m["contig"], a0 + int(m["f"]) - 1, a0 + int(m["t"]) - 1))
cds_by_acc = {}
rows = []
for acc, contig, ga, gb in hits:
    if acc not in cds_by_acc:
        p = os.path.join(repo, "data/genomes", acc + ".gff.gz")
        cds_by_acc[acc] = genome_io.read_cds(p) if os.path.exists(p) else None
    cds = (cds_by_acc[acc] or {}).get(contig, [])
    # model orientation: + if ga < gb; reverse reads the other strand
    model_plus = ga < gb
    lo, hi = min(ga, gb), max(ga, gb)
    rev_strand = "-" if model_plus else "+"
    # reverse orientation: reading strand rev_strand; hit end is lo for "-", hi for "+"
    best = None
    for s, e, st in cds:
        if st != rev_strand:
            continue
        if rev_strand == "-":
            start, d = e, lo - e        # start codon at e; distance past the hit's end (lo)
        else:
            start, d = s, s - hi
        if -40 <= d <= 500 and (best is None or d < best[0]):
            best = (d, s, e, st)
    between = []
    if best:
        a, b = (best[2], lo) if rev_strand == "-" else (hi, best[1])
        between = [(s, e, st) for s, e, st in cds if s < b and e > a and (s, e, st) != best[1:]]
    rows.append((genus.get(acc, "?"), acc, contig, lo, hi, "+" if model_plus else "-",
                 best[0] if best else "", len(between), ",".join(f"{s}-{e}{st}" for s, e, st in between)))
rows.sort()
print("genus\tacc\tcontig\tlo\thi\tmodel_strand\tdist_to_reverse_downstream_start\tcds_between\tbetween")
for r in rows:
    print("\t".join(map(str, r)))
with_gene = [r for r in rows if r[6] != ""]
print(f"# {len(rows)} hits in {len({r[0] for r in rows})} genera; {len(with_gene)} with a reverse-strand downstream CDS;"
      f" of those, {sum(1 for r in with_gene if r[7] == 0)} with no CDS of either strand in between;"
      f" distances {sorted(r[6] for r in with_gene)}")
