#!/usr/bin/env python3
"""Pick more GTDB species representatives of one class (or of a few taxa), to
make a group's database dense where a motif lives.

Usage: dense_pick.py <reps.tsv> <taxa> <tax.tsv> <db list> <out.tsv>
                     [--per-genus 2] [--quality strict|medium] [--seed 20261130]

pick_neighbors.py samples a query's class in strata with caps (40 genomes of
the query's genus, 50 of its family, 40 of its order, 20 of the rest of the
class), so a group database holds a few percent of a large class: 128 of the
1,928 Terriglobia representatives that pass the quality filter, in 86 of 290
genera. A motif confined to the class then has few homologs to show
covariation with. This tops every genus of <taxa> up to --per-genus genomes,
counting the genomes of <db list> (accessions, one per line; their genera come
from <tax.tsv>, accession and GTDB taxonomy). <taxa> is one GTDB taxon or a
comma-separated list, at any rank (c__Terriglobia, or
o__Caldilineales,o__SSC4); a genome counts when any rank of its taxonomy is in
the list. --per-genus 0 takes every representative that passes the filter.

--quality strict (the default) is pick_neighbors.py's filter: CheckM2
completeness >= 90, contamination <= 5, at most 300 contigs. --quality medium
is MIMAG's medium-quality draft: completeness >= 50, contamination <= 10, any
number of contigs; for collecting one gene's leader from every species of an
order, where most species are known only from metagenome-assembled genomes and
a fragmented genome still carries most genes. Within a genus, isolates come
before metagenome-assembled and single-cell genomes, then a seeded random
order. Writes the new genomes in neighbors.tsv's columns, stratum "dense".
"""
import csv
import random
import sys
from collections import defaultdict

QUALITY = {"strict": (90.0, 5.0, 300), "medium": (50.0, 10.0, None)}


def main():
    argv = sys.argv[1:]
    opts = {"--per-genus": "2", "--seed": "20261130", "--quality": "strict"}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = argv.pop(0)
        else:
            pos.append(x)
    if len(pos) != 5 or opts["--quality"] not in QUALITY:
        raise SystemExit(__doc__)
    reps, taxa_arg, taxp, listp, out = pos
    taxa = {t.strip() for t in taxa_arg.split(",") if t.strip()}
    per_genus = int(opts["--per-genus"])
    min_comp, max_cont, max_contigs = QUALITY[opts["--quality"]]
    rng = random.Random(int(opts["--seed"]))

    def inside(t):
        return any(x in taxa for x in t)

    tax = {}
    with open(taxp, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 1:
                tax[f[0]] = f[1]
    with open(listp, encoding="ascii") as fh:
        have = {ln.strip() for ln in fh if ln.strip()}
    count = defaultdict(int)
    for a in have:
        t = tax.get(a, "").split(";")
        if len(t) > 5 and inside(t):
            count[t[5]] += 1
    had = (sum(count.values()), len(count))
    csv.field_size_limit(10**9)
    pool = defaultdict(list)
    with open(reps, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            t = r["gtdb_taxonomy"].split(";")
            if len(t) < 7 or not inside(t):
                continue
            try:
                ok = (float(r["checkm2_completeness"]) >= min_comp
                      and float(r["checkm2_contamination"]) <= max_cont
                      and (max_contigs is None or int(r["contig_count"]) <= max_contigs))
            except ValueError:
                ok = False
            acc = r["accession"].split("_", 1)[1]
            if not ok or acc in have:
                continue
            cat = r["ncbi_genome_category"]
            iso = 0 if "metagenome" in cat or "single cell" in cat else 1
            pool[t[5]].append((-iso, rng.random(), acc, r))
    picked = []
    for genus in sorted(pool):
        need = len(pool[genus]) if per_genus == 0 else per_genus - count[genus]
        for _, _, acc, r in sorted(pool[genus])[:max(0, need)]:
            picked.append((acc, r))
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("accession\tstratum\tassembly_name\tcontigs\tgenome_size\tcategory\ttaxonomy\n")
        for acc, r in picked:
            fh.write("\t".join([acc, "dense", r["ncbi_assembly_name"], r["contig_count"],
                                r["genome_size"], r["ncbi_genome_category"] or "isolate",
                                r["gtdb_taxonomy"]]) + "\n")
    size = sum(int(r["genome_size"]) for _, r in picked)
    genera = {r["gtdb_taxonomy"].split(";")[5] for _, r in picked}
    new_genera = sum(1 for g in genera if count.get(g, 0) == 0)
    print(f"{out}: {len(picked)} genomes ({size / 1e6:.0f} Mb) in {len(genera)} genera, "
          f"{new_genera} of them new to the database; the database had {had[0]} genomes of "
          f"{taxa_arg} in {had[1]} genera", file=sys.stderr)


if __name__ == "__main__":
    main()
