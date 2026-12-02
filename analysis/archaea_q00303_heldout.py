#!/usr/bin/env python3
"""Post hoc report on the held-out hits of y24 q00303, the Acidianus hairpin:
where the hits come from, and what follows the stem. It is reported beside
the verdict, never instead of it (prereg/archaea/README.md).

Usage: archaea_q00303_heldout.py <test dir> <frozen.sto> <seen.txt> <db.list>
                                 <tax.tsv> <added_gtdb.tsv> <added.tsv> <out.tsv>

<test dir> is prereg_test.py's work/heldout_archaea/<lead>/dense, holding
heldout_overlap.py's overlap.tsv and heldout_context.py's context.tsv.
<db.list> lists the searched database's genomes (work/dense/sulfolobales.fa.list:
the archaea database's and the added ones). A genome's source and taxonomy come
from list 1 (<added_gtdb.tsv>, prereg/archaea/added_gtdb.tsv), list 2
(<added.tsv>, skani_assign.py's added.tsv, whose genus is the one NCBI names)
or else the archaea database (<tax.tsv>, yield/tax.tsv, GTDB's taxonomy).

Writes <out.tsv>, one row per held-out hit: the hit, its genome, where the
genome comes from (database, list 1 or list 2), family, genus (empty when NCBI
names none), the identity to the nearest frozen row (overlap.tsv) and the
hit's place against the nearest WP_110379531.1-family gene (context.tsv).
Prints counts by source, family and genus; the held-out genera that no
genome in <seen.txt> (the genomes the prediction saw) belongs to; and, for each
family and source, how many held-out genomes were searched and how many have a
hit. For the held-out Sulfolobaceae genomes without a hit, it prints each one's
assembly size and contigs, and its size rank among the added Sulfolobaceae
genomes (lists 1 and 2).

The stem tail: for each sequence of <test dir>/test.sto and of <frozen.sto>,
the 8 nt that follow the outermost pair's 3' column (gaps skipped), with the
number holding 4 or more U. That is candidates.py's intrinsic-terminator tail,
read on the frozen (+) strand only, where the pair types put the fold
(pair_types.py). The commonest tails are printed.
"""
import collections
import csv
import sys


def rows(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rank(tax, prefix):
    for part in tax.split(";"):
        if part.startswith(prefix):
            return part[len(prefix):]
    return ""


def read_sto(path):
    seqs, ss = {}, ""
    for ln in open(path, encoding="ascii"):
        if ln.startswith("#=GC") and ln.split()[1] == "SS_cons":
            ss += ln.split()[2]
        elif ln.strip() and not ln.startswith(("#", "//")):
            name, s = ln.split()[:2]
            seqs[name] = seqs.get(name, "") + s.upper().replace("T", "U")
    return seqs, ss


def tail(path):
    seqs, ss = read_sto(path)
    j = max(k for k, c in enumerate(ss) if c in ">)]}")      # 0-based last paired column
    tails = ["".join(c for c in s[j + 1:] if c.isalpha())[:8] for s in seqs.values()]
    tails = [t for t in tails if len(t) == 8]
    urich = sum(1 for t in tails if t.count("U") >= 4)
    common = ", ".join(f"{t} {n}" for t, n in collections.Counter(tails).most_common(5))
    return (f"{path.rsplit('/', 1)[-1]}: {len(seqs)} sequences, {len(tails)} with 8 nt after the stem "
            f"(column {j + 1} of {len(ss)}); 4 or more U in them: {urich}; commonest: {common}")


def main():
    tdir, frozen, seen_txt, db_list, tax_tsv, gtdb_tsv, ncbi_tsv, out = sys.argv[1:9]
    db = [ln.strip() for ln in open(db_list, encoding="ascii") if ln.strip()]
    tax, size = {}, {}
    for ln in open(tax_tsv, encoding="utf-8"):
        f = ln.rstrip("\n").split("\t")
        if len(f) >= 2:
            tax[f[0]] = ("database", f[1])
    for src, path in (("list 1", gtdb_tsv), ("list 2", ncbi_tsv)):
        for r in rows(path):
            tax[r["accession"]] = (src, r["taxonomy"])
            size[r["accession"]] = (int(r["genome_size"]), r["contigs"])
    overlap = {r["hit"]: r for r in rows(f"{tdir}/overlap.tsv")}
    context = {r["hit"]: r for r in rows(f"{tdir}/context.tsv")}
    out_rows = []
    for hit in context:
        acc = hit.split("|")[0]
        src, t = tax[acc]
        o, c = overlap[hit], context[hit]
        out_rows.append([hit, acc, src, rank(t, "f__"), rank(t, "g__"), f"{float(o['max_id']):.2f}",
                         c["past_end"], c["where"]])
    if set(overlap) != set(context):
        sys.exit("overlap.tsv and context.tsv list different hits")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["hit", "accession", "source", "family", "genus", "max_id", "past_end", "where"])
        w.writerows(out_rows)
    n = len(out_rows)
    genomes = len({r[1] for r in out_rows})
    print(f"{n} held-out hits in {genomes} genomes")
    for k, name in ((2, "source"), (3, "family"), (4, "genus")):
        cnt = collections.Counter(r[k] or "(none named)" for r in out_rows)
        print(f"by {name} ({len(cnt)}): " + ", ".join(f"{v} {c}" for v, c in cnt.most_common()))
    seen = [ln.strip() for ln in open(seen_txt, encoding="ascii") if ln.strip()]
    if any(a not in tax for a in db) or any(a not in db for a in seen) or any(r[1] not in db for r in out_rows):
        sys.exit("a genome of the database, the seen list or the hits has no taxonomy or is not in the database")
    seen_genera = {rank(tax[a][1], "g__") for a in seen}
    new = sorted({r[4] for r in out_rows if r[4] and r[4] not in seen_genera})
    print(f"genera of the {len(seen)} seen genomes ({len(seen_genera)}): {', '.join(sorted(seen_genera))}")
    print(f"named held-out genera not among them ({len(new)}): {', '.join(new)}")
    held = [a for a in db if a not in set(seen)]
    hit_accs = {r[1] for r in out_rows}
    print(f"held-out genomes searched: {len(held)} of {len(db)}; with a hit: {len(hit_accs)}")
    fams = collections.Counter(rank(tax[a][1], "f__") for a in held)
    for fam in sorted({rank(tax[a][1], "f__") for a in hit_accs}):
        for src in ("database", "list 1", "list 2"):
            n = sum(1 for a in held if tax[a][0] == src and rank(tax[a][1], "f__") == fam)
            k = sum(1 for a in hit_accs if tax[a][0] == src and rank(tax[a][1], "f__") == fam)
            if n:
                print(f"  {fam}, {src}: {n} held-out genomes, {k} with a hit")
    print(f"  held-out genomes of other families: {sum(v for f, v in fams.items() if f not in {rank(tax[a][1], 'f__') for a in hit_accs})}, none with a hit")
    added = sorted((size[a][0], a) for a in held if a in size and rank(tax[a][1], "f__") == "Sulfolobaceae")
    sizes = [x for x, _ in added]
    mid = len(sizes) // 2
    median = sizes[mid] if len(sizes) % 2 else (sizes[mid - 1] + sizes[mid]) / 2
    print(f"held-out Sulfolobaceae genomes without a hit (size rank among the {len(added)} added ones, "
          f"median size {median / 1e6:.2f} Mb):")
    for a in held:
        if rank(tax[a][1], "f__") == "Sulfolobaceae" and a not in hit_accs:
            r = [x for _, x in added].index(a) + 1 if a in size else "-"
            sz = f"{size[a][0] / 1e6:.2f} Mb in {size[a][1]} contigs" if a in size else "size not listed"
            print(f"  {a} ({tax[a][0]}, genus {rank(tax[a][1], 'g__') or 'not named'}): {sz}, rank {r}")
    print(tail(f"{tdir}/test.sto"))
    print(tail(frozen))


if __name__ == "__main__":
    main()
