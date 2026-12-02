#!/usr/bin/env python3
"""Gene-family databases for the coding-window negative controls.

Usage: cds_family.py proteome <genome store> <genome list> <out.faa>
       cds_family.py family <query dir> <genome store> <proteome.faa>
                     [--per-genome 3] [--evalue 1e-5] [--threads 2] [--name family]

The expansion step (expand.py) searches a database of intergenic regions. A
coding window cannot be expanded that way, so its control database is the
window's own gene family instead: the nucleotide sequences of the genes whose
proteins match the window's parent gene. Searching it with expand.py --Z set
to the IGR database's search space keeps the E-value thresholds the same.

proteome: translate every Prodigal CDS of the genomes in <genome list> (first
          column, header skipped; igr_db.py's .tsv works) with table 11. Names
          are <accession>|<contig>|<start>-<end>|<strand>.
family:   for each window in <query dir>/cdsctl/windows.tsv, find the query
          CDS that contains it and search its protein against the proteome
          (MMseqs2). Keep the best --per-genome matches per genome and write
          their genes, in gene orientation, to <query dir>/cdsctl/family.fa
          (named <accession>|<contig>|<start>-<end>, deduplicated), with an
          esl-sfetch index, plus family.tsv (window, parent gene, matches).
          --name NAME writes cdsctl/NAME.fa, NAME.tsv and the search files
          instead, so one query's windows can get families from several
          proteomes (dense_controls.sh).
"""
import csv
import os
import shutil
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402
from context import translate  # noqa: E402

MMSEQS = shutil.which("mmseqs") or os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mmseqs")
SFETCH = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "esl-sfetch")


def gene_nt(seqs, contig, s, e, strand):
    nt = seqs[contig][s - 1:e]
    return genome_io.revcomp(nt) if strand == "-" else nt


def proteome(store, listfile, out):
    with open(listfile, encoding="utf-8") as fh:
        accs = [ln.split("\t")[0].strip() for i, ln in enumerate(fh) if i and ln.strip()]
    n = 0
    with open(out + ".part", "w", encoding="ascii") as faa:
        for acc in accs:
            gff, fna = (os.path.join(store, acc + x) for x in (".gff.gz", ".fna.gz"))
            if not (os.path.exists(gff) and os.path.exists(fna)):
                continue
            seqs = genome_io.read_fasta(fna)
            for contig, genes in genome_io.read_cds(gff).items():
                for s, e, st in genes:
                    p = translate(gene_nt(seqs, contig, s, e, st))
                    if len(p) >= 30:
                        faa.write(f">{acc}|{contig}|{s}-{e}|{st}\n{p}\n")
                        n += 1
    os.replace(out + ".part", out)
    print(f"{out}: {n} proteins from {len(accs)} genomes", file=sys.stderr)


def family(qdir, store, faa, opts):
    cdir = os.path.join(qdir, "cdsctl")
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    seqs = genome_io.read_fasta(os.path.join(store, chrom + ".fna.gz"))
    cds = genome_io.read_cds(os.path.join(store, chrom + ".gff.gz"))
    wins = list(csv.DictReader(open(os.path.join(cdir, "windows.tsv"), encoding="utf-8"),
                               delimiter="\t"))
    parent = {}
    name = opts["--name"]
    qfa = os.path.join(cdir, name + ".query.faa")
    with open(qfa, "w", encoding="ascii") as out:
        for w in wins:
            ws, we = int(w["start"]), int(w["end"])
            g = next(((s, e, st) for s, e, st in cds.get(w["contig"], [])
                      if s <= ws and we <= e and st == w["strand"]), None)
            if g is None:
                continue
            parent[w["id"]] = g
            out.write(f">{w['id']}\n{translate(gene_nt(seqs, w['contig'], *g))}\n")
    m8 = os.path.join(cdir, name + ".m8")
    tmp = os.path.join(cdir, name + ".mmseqs.tmp")
    subprocess.run([MMSEQS, "easy-search", qfa, faa, m8 + ".part", tmp, "-e",
                    str(opts["--evalue"]), "--max-seqs", "5000", "--threads",
                    str(opts["--threads"]), "-v", "1"], check=True)
    shutil.rmtree(tmp, ignore_errors=True)
    os.replace(m8 + ".part", m8)
    best = defaultdict(list)                    # window -> [(evalue, target)]
    with open(m8, encoding="ascii") as fh:
        for line in fh:
            f = line.split("\t")
            best[f[0]].append((float(f[10]), f[1]))
    keep = defaultdict(list)                    # genome -> [(contig, s, e, strand)]
    rows = []
    for wid in parent:
        per, n = defaultdict(int), 0
        for _, t in sorted(best.get(wid, [])):
            acc, contig, span, st = t.split("|")
            if per[acc] >= opts["--per-genome"]:
                continue
            per[acc] += 1
            s, e = (int(x) for x in span.split("-"))
            keep[acc].append((contig, s, e, st))
            n += 1
        rows.append((wid, "%s:%d-%d%s" % (chrom, *parent[wid]), n, len(per)))
    out_fa = os.path.join(cdir, name + ".fa")
    written = 0
    with open(out_fa + ".part", "w", encoding="ascii") as out:
        for acc, genes in keep.items():
            gseqs = genome_io.read_fasta(os.path.join(store, acc + ".fna.gz"))
            for contig, s, e, st in sorted(set(genes)):
                out.write(f">{acc}|{contig}|{s}-{e}\n{gene_nt(gseqs, contig, s, e, st)}\n")
                written += 1
    os.replace(out_fa + ".part", out_fa)
    subprocess.run([SFETCH, "--index", out_fa], check=True, stdout=subprocess.DEVNULL)
    with open(os.path.join(cdir, name + ".tsv"), "w", encoding="utf-8") as fh:
        fh.write("window\tparent\tmatches\tgenomes\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"{qdir}: {len(parent)} windows with a parent gene, {written} family genes",
          file=sys.stderr)


def main():
    argv = sys.argv[1:]
    if not argv:
        raise SystemExit(__doc__)
    cmd, argv = argv[0], argv[1:]
    opts = {"--per-genome": 3, "--evalue": 1e-5, "--threads": 2, "--name": "family"}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = type(opts[x])(argv.pop(0))
        else:
            pos.append(x)
    if cmd == "proteome":
        proteome(*pos)
    elif cmd == "family":
        family(pos[0], pos[1], pos[2], opts)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
