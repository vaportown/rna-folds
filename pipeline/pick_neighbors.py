#!/usr/bin/env python3
"""Pick a stratified sample of GTDB species representatives around a query.

Usage: pick_neighbors.py <reps.tsv> <query GTDB taxonomy> <out.tsv> [seed]
       [--caps genus,family,order,class]

Strata: other species of the query's genus, other genera of its family, other
families of its order, other orders of its class. Within a stratum we
round-robin over the next rank down, so one large genus cannot fill a stratum.
Quality: CheckM2 completeness >= 90, contamination <= 5, <= 300 contigs.
Isolates come before metagenome-assembled genomes at equal rank.
"""
import csv
import random
import sys
from collections import defaultdict

RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def parse_tax(t):
    parts = dict(x.split("__", 1) for x in t.split(";") if "__" in x)
    return [parts.get(r, "") for r in RANKS]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    caps = [40, 50, 40, 20]
    if "--caps" in sys.argv:
        caps = [int(x) for x in sys.argv[sys.argv.index("--caps") + 1].split(",")]
        args = [a for a in args if a != sys.argv[sys.argv.index("--caps") + 1]]
    reps_path, qtax, out = args[0], args[1], args[2]
    seed = int(args[3]) if len(args) > 3 else 20261130
    rng = random.Random(seed)
    q = parse_tax(qtax)
    csv.field_size_limit(10**9)
    pool = []
    with open(reps_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                ok = (float(row["checkm2_completeness"]) >= 90
                      and float(row["checkm2_contamination"]) <= 5
                      and int(row["contig_count"]) <= 300)
            except ValueError:
                ok = False
            if not ok:
                continue
            t = parse_tax(row["gtdb_taxonomy"])
            if t[2] != q[2] or not q[2]:      # same class only
                continue
            if q[6] and t[6] == q[6]:         # never the query's own species
                continue
            row["_t"] = t
            row["_iso"] = 0 if "metagenome" in row["ncbi_genome_category"] or \
                "single cell" in row["ncbi_genome_category"] else 1
            row["_r"] = rng.random()
            pool.append(row)

    def stratum(level):
        """level 5 = same genus, 4 = same family, 3 = same order, 2 = same class"""
        out_rows = []
        for r in pool:
            t = r["_t"]
            if t[:level + 1] != q[:level + 1]:
                continue
            if level < 5 and q[level + 1] and t[level + 1] == q[level + 1]:
                continue  # belongs to a closer stratum
            if level == 5 and not q[5]:
                continue
            out_rows.append(r)
        return out_rows

    picked = []
    for level, cap, name in ((5, caps[0], "genus"), (4, caps[1], "family"),
                             (3, caps[2], "order"), (2, caps[3], "class")):
        rows = stratum(level)
        groups = defaultdict(list)
        sub = level + 1 if level < 5 else 6  # round-robin over the next rank
        for r in rows:
            groups[r["_t"][sub]].append(r)
        for g in groups.values():
            g.sort(key=lambda r: (-r["_iso"], r["_r"]))
        order = sorted(groups, key=lambda k: rng.random())
        n, i = 0, 0
        while n < cap and any(groups[k] for k in order):
            k = order[i % len(order)]
            if groups[k]:
                r = groups[k].pop(0)
                picked.append((name, r))
                n += 1
            i += 1
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("accession\tstratum\tassembly_name\tcontigs\tgenome_size\tcategory\ttaxonomy\n")
        for name, r in picked:
            acc = r["accession"].split("_", 1)[1]
            fh.write("\t".join([acc, name, r["ncbi_assembly_name"], r["contig_count"],
                                r["genome_size"], r["ncbi_genome_category"] or "isolate",
                                r["gtdb_taxonomy"]]) + "\n")
    counts = defaultdict(int)
    for name, _ in picked:
        counts[name] += 1
    print(out, dict(counts), "total", len(picked), file=sys.stderr)


if __name__ == "__main__":
    main()
