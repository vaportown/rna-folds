#!/usr/bin/env python3
"""Build one BLAST database from a query's neighbour genomes.

Usage: blastdb.py <neighbors.tsv> <genome store> <out dir>

Contigs are renamed g<genome index>c<contig index> so every id is short and
unambiguous; <out dir>/contigs.tsv maps them back (id, assembly, original
contig, length). Genomes missing from the store are listed and skipped.
"""
import csv
import gzip
import os
import subprocess
import sys

MAKEBLASTDB = "makeblastdb"


def main():
    nb_path, store, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    with open(nb_path, encoding="utf-8") as fh:
        nbs = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    fasta = os.path.join(out, "neighbors.fa")
    missing = []
    with open(fasta, "w", encoding="ascii") as fa, \
            open(os.path.join(out, "contigs.tsv"), "w", encoding="utf-8") as tsv:
        tsv.write("id\tassembly\tcontig\tlength\n")
        for gi, acc in enumerate(nbs, 1):
            path = os.path.join(store, acc + ".fna.gz")
            if not os.path.exists(path):
                missing.append(acc)
                continue
            ci, name, n = 0, None, 0
            with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
                for line in fh:
                    if line.startswith(">"):
                        if name is not None:
                            tsv.write(f"{cid}\t{acc}\t{name}\t{n}\n")
                        ci += 1
                        cid = f"g{gi:04d}c{ci:04d}"
                        name, n = line[1:].split()[0], 0
                        fa.write(f">{cid}\n")
                    else:
                        s = line.strip()
                        n += len(s)
                        fa.write(s.upper() + "\n")
            if name is not None:
                tsv.write(f"{cid}\t{acc}\t{name}\t{n}\n")
    subprocess.run([MAKEBLASTDB, "-in", fasta, "-dbtype", "nucl", "-parse_seqids",
                    "-out", os.path.join(out, "neighbors"), "-title", "neighbors"],
                   check=True, stdout=subprocess.DEVNULL)
    os.remove(fasta)
    print(f"{out}: {len(nbs) - len(missing)} genomes; missing {missing}", file=sys.stderr)


if __name__ == "__main__":
    main()
