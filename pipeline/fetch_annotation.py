#!/usr/bin/env python3
"""Fetch NCBI feature tables for chromosomes and flatten the CDS products.

Usage: fetch_annotation.py <out dir> <nuccore accession> [...]

Writes <out dir>/<acc>.ft (as fetched) and <acc>.genes.tsv with one row per CDS:
start, end, strand, locus_tag, gene, product (1-based, start <= end).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncbi  # noqa: E402

LOC = re.compile(r"^[<>]?(\d+)\t[<>]?(\d+)\t(\S+)\s*$")
CONT = re.compile(r"^[<>]?(\d+)\t[<>]?(\d+)\s*$")
QUAL = re.compile(r"^\t\t\t(\S+)\t?(.*)$")


def flatten(text):
    feats, cur = [], None
    for line in text.splitlines():
        m = LOC.match(line)
        if m:
            cur = {"a": int(m.group(1)), "b": int(m.group(2)), "kind": m.group(3), "q": {}}
            feats.append(cur)
            continue
        m = CONT.match(line)
        if m and cur is not None:
            continue  # extra intervals of a joined feature; the first interval's span is kept
        m = QUAL.match(line)
        if m and cur is not None:
            cur["q"].setdefault(m.group(1), m.group(2).strip())
    genes = {}
    rows = []
    for f in feats:
        if f["kind"] == "gene":
            genes[(f["a"], f["b"])] = f["q"]
    for f in feats:
        if f["kind"] not in ("CDS", "tRNA", "rRNA", "ncRNA", "tmRNA"):
            continue
        g = genes.get((f["a"], f["b"]), {})
        strand = "+" if f["a"] <= f["b"] else "-"
        a, b = sorted((f["a"], f["b"]))
        rows.append((a, b, strand, f["kind"], g.get("locus_tag", f["q"].get("locus_tag", "")),
                     g.get("gene", f["q"].get("gene", "")), f["q"].get("product", "")))
    rows.sort()
    return rows


def main():
    out, accs = sys.argv[1], sys.argv[2:]
    os.makedirs(out, exist_ok=True)
    for acc in accs:
        ft = os.path.join(out, acc + ".ft")
        if not os.path.exists(ft):
            text = ncbi.eutil("efetch", db="nuccore", id=acc, rettype="ft", retmode="text")
            with open(ft + ".part", "wb") as fh:
                fh.write(text)
            os.replace(ft + ".part", ft)
        rows = flatten(open(ft, encoding="utf-8", errors="replace").read())
        with open(os.path.join(out, acc + ".genes.tsv"), "w", encoding="utf-8") as fh:
            fh.write("start\tend\tstrand\tkind\tlocus_tag\tgene\tproduct\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        print(acc, len(rows), "features", file=sys.stderr)


if __name__ == "__main__":
    main()
