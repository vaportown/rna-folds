#!/usr/bin/env python3
"""Pick query genomes for the yield run: one or more per GTDB class.

Usage: pick_queries.py <reps.tsv> <plan.tsv> <out.tsv> [--exclude-genera a,b,...]
                       [--min-size BP]

<plan.tsv> has columns phylum, class, n: how many queries to take from each
class. Candidates are GTDB species representatives with CheckM2 completeness
>= 95, contamination <= 2, a complete genome or chromosome assembly, and
translation table 11, and at least --min-size bp (default 1,200,000, which
keeps out reduced endosymbiont genomes). Queries are ranked RefSeq first (for its gene names),
then by fewest contigs, then by completeness minus 5 x contamination. A query
needs at least 2 other high-quality representatives in its family, so the
BLAST step has relatives to find conserved segments in; several queries from
one class come from different orders. Genera in --exclude-genera (genomes
already screened) are skipped.

Writes <out.tsv>: dir name, accession (without the GTDB RS_/GB_ prefix),
GTDB taxonomy, organism, contigs, genome size, and how many high-quality
representatives share its genus, family, order and class.
"""
import csv
import re
import sys
from collections import Counter

RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def tax(t):
    parts = dict(x.split("__", 1) for x in t.split(";") if "__" in x)
    return [parts.get(r, "") for r in RANKS]


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    excl, min_size = set(), 1_200_000
    for flag in ("--exclude-genera", "--min-size"):
        if flag in sys.argv:
            val = sys.argv[sys.argv.index(flag) + 1]
            args = [a for a in args if a != val]
            if flag == "--exclude-genera":
                excl = set(val.split(","))
            else:
                min_size = int(val)
    reps_path, plan_path, out_path = args[:3]
    plan = [(r["phylum"], r["class"], int(r["n"])) for r in
            csv.DictReader(open(plan_path, encoding="utf-8"), delimiter="\t")]
    want = {(p, c) for p, c, _ in plan}
    hq = Counter()
    cands = []
    for r in csv.DictReader(open(reps_path, encoding="utf-8"), delimiter="\t"):
        t = tax(r["gtdb_taxonomy"])
        comp, cont = num(r["checkm2_completeness"]), num(r["checkm2_contamination"], 99)
        contigs = int(num(r["contig_count"], 9999))
        if comp >= 90 and cont <= 5 and contigs <= 300:
            for k in range(2, 6):                 # class, order, family, genus
                hq[tuple(t[:k + 1])] += 1
        if (t[1], t[2]) not in want or t[5] in excl:
            continue
        if comp < 95 or cont > 2 or r["ncbi_assembly_level"] not in ("Complete Genome", "Chromosome"):
            continue
        if r["ncbi_translation_table"] not in ("11", "") or num(r["genome_size"]) < min_size:
            continue
        cands.append((r, t, comp, cont, contigs))

    def key(c):
        r, t, comp, cont, contigs = c
        return (not r["accession"].startswith("RS_"), contigs, -(comp - 5 * cont))

    out = []
    for p, cl, n in plan:
        taken_orders = set()
        pool = sorted((c for c in cands if (c[1][1], c[1][2]) == (p, cl)), key=key)
        for r, t, comp, cont, contigs in pool:
            if len([o for o in out if (o[2][1], o[2][2]) == (p, cl)]) >= n:
                break
            if t[3] in taken_orders or hq[tuple(t[:5])] < 3:   # family incl. the query
                continue
            taken_orders.add(t[3])
            out.append((r, comp, t, cont, contigs))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("dir\taccession\ttaxonomy\torganism\tcontigs\tgenome_size\t"
                 "genus_hq\tfamily_hq\torder_hq\tclass_hq\n")
        for i, (r, comp, t, cont, contigs) in enumerate(out, 1):
            name = re.sub(r"[^A-Za-z0-9]+", "_", r["ncbi_organism_name"]).strip("_")[:40]
            acc = r["accession"].split("_", 1)[1]
            fh.write("\t".join(str(x) for x in (
                "y%02d-%s" % (i, name), acc, r["gtdb_taxonomy"], r["ncbi_organism_name"],
                contigs, r["genome_size"], hq[tuple(t[:6])], hq[tuple(t[:5])],
                hq[tuple(t[:4])], hq[tuple(t[:3])])) + "\n")
    print(f"{out_path}: {len(out)} queries from {len(plan)} classes", file=sys.stderr)


if __name__ == "__main__":
    main()
