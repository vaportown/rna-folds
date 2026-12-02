#!/usr/bin/env python3
"""Which lineages carry a lead: genomes with a hit among the genomes whose leader was searched.

Usage (from data/): lineage_spec.py <leaders.fa> <hits.fa> <order> [--seen <seen.txt>]

Leaders are named acc|contig|from-to|strand. Hits may be refine.py's r<N>.fa
(names leader/from-to) or a genome search's hits (acc|contig|from-to); both
are matched to leaders by genome accession. Taxonomy (GTDB strings) comes from
yield/tax.tsv, work/deep/tax.tsv and work/dense/*.tax.tsv. Prints counts by
class and order, by family within <order>, and the genera with a hit; with
--seen, also the counts without the genomes listed there.
"""
import collections
import glob
import sys


def rank(t, k):
    for x in t.split(";"):
        if x.startswith(k + "__"):
            return x[3:] or "?"
    return "?"


def main():
    a = sys.argv[1:]
    seen = set()
    if "--seen" in a:
        i = a.index("--seen")
        seen = {ln.strip() for ln in open(a[i + 1], encoding="ascii") if ln.strip()}
        del a[i:i + 2]
    leaders_fa, hits_fa, order = a
    tax = {}
    for p in ["yield/tax.tsv", "work/deep/tax.tsv"] + sorted(glob.glob("work/dense/*.tax.tsv")):
        for ln in open(p, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0].startswith("GC"):
                tax.setdefault(f[0], f[-1])
    leaders = {}
    for ln in open(leaders_fa, encoding="ascii"):
        if ln.startswith(">"):
            leaders.setdefault(ln[1:].split("|")[0], ln[1:].split()[0])
    hit_acc = {ln[1:].split("|")[0] for ln in open(hits_fa, encoding="ascii") if ln.startswith(">")}
    outside = hit_acc - set(leaders)
    print(f"genomes with a leader {len(leaders)}, with a hit {len(hit_acc & set(leaders))}"
          f" (hits in genomes without a searched leader: {len(outside)})")
    for label, keep in (("all genomes", lambda acc: True), ("without seen genomes", lambda acc: acc not in seen)):
        if label != "all genomes" and not seen:
            continue
        accs = [acc for acc in leaders if keep(acc)]
        co, coh, fam, famh, gen, genh = (collections.Counter() for _ in range(6))
        for acc in accs:
            t = tax.get(acc, "")
            key = (rank(t, "c"), rank(t, "o"))
            co[key] += 1
            coh[key] += acc in hit_acc
            if key[1] == order:
                fam[rank(t, "f")] += 1
                famh[rank(t, "f")] += acc in hit_acc
                gen[rank(t, "g")] += 1
                genh[rank(t, "g")] += acc in hit_acc
        n_hit = sum(coh.values())
        print(f"\n{label}: {len(accs)} genomes, {n_hit} with a hit")
        for (c, o), n in sorted(co.items(), key=lambda kv: (-kv[1], kv[0])):
            print(f"  {c:<24} {o:<24} {coh[(c, o)]:>4}/{n:<4} {coh[(c, o)] / n:4.0%}")
        print(f"  families of {order}:")
        for f, n in fam.most_common():
            print(f"    {f:<28} {famh[f]:>4}/{n:<4} {famh[f] / n:4.0%}")
        g_hit = sum(1 for g in gen if genh[g])
        print(f"  genera of {order}: {g_hit} of {len(gen)} have a hit; genera with leaders but no hit "
              f"(leaders): " + ", ".join(f"{g} ({n})" for g, n in gen.most_common() if not genh[g]))


if __name__ == "__main__":
    main()
