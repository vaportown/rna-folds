#!/usr/bin/env python3
"""rows_to_assemblies.py <out.tsv> <alignment.sto>...
Every sequence of a published alignment, including the ones its #=GF DUPLICATES
lines collapse, mapped to its NCBI assembly (pipeline/ncbi.py, cached in out.tsv).
Columns: alignment, row, nuccore, assembly, assembly name, kind (row or duplicate)."""
import csv, os, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncbi  # noqa: E402

out, stos = sys.argv[1], sys.argv[2:]
cache = {}
if os.path.exists(out):
    for r in csv.DictReader(open(out), delimiter="\t"):
        cache[r["nuccore"]] = (r["assembly"], r["assembly_name"])
rows = []
for sto in stos:
    tag = os.path.basename(sto).split("_")[0].split("-NC")[0]
    for ln in open(sto, encoding="utf-8", errors="replace"):
        if ln.startswith("#=GF DUPLICATES"):
            for grp in ln.split()[2:]:
                for i, n in enumerate(grp.split("=")):
                    rows.append((tag, n, "duplicate" if i else "row"))
        elif ln.strip() and not ln.startswith(("#", "//")):
            rows.append((tag, ln.split()[0], "row"))
seen, outrows = set(), []
for tag, n, kind in rows:
    if (tag, n) in seen:
        continue
    seen.add((tag, n))
    nuc = n.split("/")[0]
    if nuc not in cache:
        if re.match(r"^(N[CZ]_|[A-Z]{1,2}_?\d)", nuc):
            try:
                cache[nuc] = ncbi.nuccore_to_assembly(nuc)
            except Exception as e:  # noqa: BLE001
                cache[nuc] = ("", f"error: {e}"[:60])
            time.sleep(0.4)
        else:
            cache[nuc] = ("", "metagenome scaffold, no NCBI record")
    a, an = cache[nuc]
    outrows.append([tag, n, nuc, a or "", an or "", kind])
with open(out + ".part", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["alignment", "row", "nuccore", "assembly", "assembly_name", "kind"])
    w.writerows(outrows)
os.replace(out + ".part", out)
for r in outrows:
    print("\t".join(r))
