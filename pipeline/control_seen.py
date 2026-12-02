#!/usr/bin/env python3
"""control_seen.py <rows.tsv> <members.tsv> <tag> <store name> <out> [species name prefix...]
Seen genomes of a published alignment: every GTDB genome of a species that gave
a row or a duplicate (rows.tsv from rows_to_assemblies.py), the row assemblies
as NCBI names them, the reference genome as the store names it, and every GTDB
genome of species whose name starts with one of the given prefixes (rows whose
record has no assembly, e.g. a suppressed scaffold)."""
import csv, re, sys
rows, members, tag, store, out = sys.argv[1:6]
prefixes = sys.argv[6:]
strip = lambda a: re.sub(r"^(RS_|GB_)", "", a)
asm = {r["assembly"] for r in csv.DictReader(open(rows), delimiter="\t")
       if r["alignment"] == tag and r["assembly"]}
nover = lambda a: a.split(".")[0]
asm_nv = {nover(a) for a in asm}
rep_of, species_of, by_rep = {}, {}, {}
for r in csv.DictReader(open(members), delimiter="\t"):
    a = strip(r["accession"]); rep = strip(r["species_rep"])
    sp = r["gtdb_taxonomy"].split(";")[-1]
    rep_of[a] = rep; species_of[rep] = sp
    by_rep.setdefault(rep, []).append(a)
reps = {rep_of[a] for a in rep_of if nover(a) in asm_nv}
reps |= {rep for rep, sp in species_of.items() if any(sp.startswith("s__" + p) for p in prefixes)}
seen = set(asm) | {store}
for rep in reps:
    seen |= set(by_rep[rep])
open(out, "w").write("\n".join(sorted(seen)) + "\n")
print(f"{tag}: {len(asm)} row assemblies, {len(reps)} species ({', '.join(sorted(species_of[r][3:] for r in reps))}), {len(seen)} genomes seen")
