#!/usr/bin/env python3
"""Build one FASTA of intergenic regions from every genome with gene calls.

Usage: igr_db.py <genome store> <out.fa> [--min 50] [--max 3000] [--flank 20]
                 [--list FILE]

Each genome needs <acc>.fna.gz and <acc>.gff.gz in the store. Records are the +
strand sequence of each IGR with --flank nt of the neighbouring genes, named
<acc>|<contig>|<flanked start>-<flanked end>, 1-based. Writes <out.fa>.part and
renames it when complete, plus <out.fa>.tsv with per-genome counts. With
--list, only the genomes whose accessions are in FILE (first column) are used.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402


def main():
    argv = sys.argv[1:]
    opts = {"--min": 50, "--max": 3000, "--flank": 20}
    pos, only = [], None
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = int(argv.pop(0))
        elif x == "--list":
            with open(argv.pop(0), encoding="utf-8") as fh:
                only = {ln.split("\t")[0].strip() for ln in fh if ln.strip()}
        else:
            pos.append(x)
    store, out = pos
    accs = sorted(f[:-len(".gff.gz")] for f in os.listdir(store) if f.endswith(".gff.gz"))
    if only is not None:
        missing = sorted(only - set(accs) - {"accession"})
        if missing:
            raise SystemExit(f"{len(missing)} listed genomes have no gene calls, e.g. {missing[:3]}")
        accs = [a for a in accs if a in only]
    total_bp = 0
    with open(out + ".part", "w", encoding="ascii") as fa, \
            open(out + ".tsv", "w", encoding="utf-8") as tsv:
        tsv.write("accession\tigrs\tbp\n")
        for acc in accs:
            fna = os.path.join(store, acc + ".fna.gz")
            if not os.path.exists(fna):
                continue
            seqs = genome_io.read_fasta(fna)
            cds = genome_io.read_cds(os.path.join(store, acc + ".gff.gz"))
            n = bp = 0
            for contig, start, end, _typ, _l, _r in genome_io.igrs(seqs, cds, opts["--min"],
                                                                   opts["--max"]):
                s = seqs[contig]
                a, b = max(1, start - opts["--flank"]), min(len(s), end + opts["--flank"])
                fa.write(f">{acc}|{contig}|{a}-{b}\n{s[a - 1:b]}\n")
                n += 1
                bp += b - a + 1
            tsv.write(f"{acc}\t{n}\t{bp}\n")
            total_bp += bp
    os.replace(out + ".part", out)
    print(f"{out}: {len(accs)} genomes, {total_bp / 1e6:.1f} Mb of IGRs", file=sys.stderr)


if __name__ == "__main__":
    main()
