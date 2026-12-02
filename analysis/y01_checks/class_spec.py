#!/usr/bin/env python3
"""Which classes and orders carry y01: hits of a search among the leaders searched.

Usage (from data/): class_spec.py <leaders.fa> <hits.fa>

Leaders are named acc|contig|from-to|strand; hits are refine.py's r<N>.fa
(names leader/from-to). Taxonomy (GTDB strings) comes from yield/tax.tsv,
work/deep/tax.tsv and work/dense/terriglobia.add.tsv.
"""
import collections
import csv
import sys

leaders_fa, hits_fa = sys.argv[1], sys.argv[2]
tax = {}
for p in ("yield/tax.tsv", "work/deep/tax.tsv"):
    try:
        for ln in open(p, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0].startswith("GC"):
                tax.setdefault(f[0], f[-1])
    except FileNotFoundError:
        pass
for r in csv.DictReader(open("work/dense/terriglobia.add.tsv", encoding="utf-8"), delimiter="\t"):
    tax.setdefault(r["accession"], r["taxonomy"])
leaders = [ln[1:].split()[0] for ln in open(leaders_fa, encoding="ascii") if ln.startswith(">")]
hits = {ln[1:].split("/")[0] for ln in open(hits_fa, encoding="ascii") if ln.startswith(">")}


def rank(t, k):
    for x in t.split(";"):
        if x.startswith(k + "__"):
            return x[3:]
    return "?"


cls, clsh, order, orderh = (collections.Counter() for _ in range(4))
missing = 0
for name in leaders:
    t = tax.get(name.split("|")[0])
    if t is None:
        missing += 1
        t = ""
    c = rank(t, "c")
    cls[c] += 1
    clsh[c] += name in hits
    if c == "Terriglobia":
        o = rank(t, "o")
        order[o] += 1
        orderh[o] += name in hits
print(f"leaders {len(leaders)}, no taxonomy {missing}, hits {len(hits)}, hits among leaders {len(hits & set(leaders))}")
for c, n in cls.most_common():
    print(f"  {c:<22} {clsh[c]:>4}/{n:<4} {clsh[c] / n:.0%}")
print("Terriglobia orders:")
for o, n in order.most_common():
    print(f"  {o:<22} {orderh[o]:>4}/{n:<4}")
