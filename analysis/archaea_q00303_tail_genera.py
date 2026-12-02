#!/usr/bin/env python3
"""Post hoc, 2026-12-01: the U-run check of archaea_q00303_tail.py by genus.

Reads its copies.tsv and counts, per genus, the copies with TTTT within
+9..+20 after the stem. The genus is the first word of the organism name in
the genome's FASTA header, after dropping "MAG:", "MAG TPA_asm:",
"uncultured" and "Candidatus"; unnamed lineages keep the family, order or
class word that NCBI gives. The genera were looked at after the result, so
this table describes it and tests nothing.

Usage: archaea_q00303_tail_genera.py <copies.tsv>
"""
import collections
import csv
import sys

DROP = ("MAG TPA_asm:", "MAG:", "uncultured", "Candidatus")


def genus(organism):
    words = organism.split()
    while words:
        for d in DROP:
            if " ".join(words[:len(d.split())]) == d:
                words = words[len(d.split()):]
                break
        else:
            break
    return words[0] if words else "?"


rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"))
by = collections.defaultdict(list)
for r in rows:
    by[genus(r["organism"])].append(r)
print("genus\tcopies\twith TTTT at +9..+20\tfrozen\theld-out\tfirst TTTT after the stem (- = none in 30 nt)")
for g, rs in sorted(by.items(), key=lambda kv: (-sum(r["urun_9_20"] == "1" for r in kv[1]), -len(kv[1]), kv[0])):
    k = sum(r["urun_9_20"] == "1" for r in rs)
    print(f"{g}\t{len(rs)}\t{k}\t{sum(r['group'] == 'frozen' for r in rs)}\t"
          f"{sum(r['group'] == 'held-out' for r in rs)}\t" + ",".join(r["first_TTTT"] or "-" for r in rs))
print(f"total\t{len(rows)}\t{sum(r['urun_9_20'] == '1' for r in rows)}")
