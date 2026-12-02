#!/usr/bin/env python3
"""Collect one gene's leader from every genome of a list (gene-anchored homologs).

Usage:
  leaders.py probe <store> <accession> <contig> <start> <end>
      print the protein of that gene (Prodigal coordinates) as FASTA
  leaders.py collect <out prefix> <probe.faa> <genome list> <proteome.faa> <tax.tsv>
      [--store DIR] [--up N] [--into N] [--evalue E] [--qcov F] [--threads N]

collect finds, in each genome of <genome list> (first column, header skipped),
the best hit of the probe's first protein (mmseqs easy-search -s 7.5, E <= --evalue,
default 1e-4, covering at least --qcov of the probe, default 0.5, against
<proteome.faa>, cds_family.py's naming acc|contig|start-end|strand; built from
the list when missing), and writes the sequence upstream of that gene: from the
end of the nearest gene before it on the contig, either strand, at most --up nt
(default 300), to --into nt into the gene (default 30), on the gene's strand. A
second protein in the probe file is the gene expected just upstream (atpB before
atpE, rplJ before rplL); each leader records whether its upstream neighbour is
that gene.

Outputs: <prefix>.fa (names acc|contig|from-to|strand, genome coordinates of the
leader and the gene's strand), <prefix>.tsv (one row per genome with a hit: the
gene, the hit's identity and coverage, the intergenic length, whether the leader
was capped at --up, the upstream neighbour's strand and identity, the taxonomy)
and <prefix>.m8 (the search).

This starts from the genes rather than from sequence similarity of intergenic
regions, the way ribosomal-protein leaders and many riboswitches were found:
every genome's leader of the gene is collected whether or not it resembles the
query's, and only a later step decides which share the motif.
"""
import csv
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cds_family  # noqa: E402
import genome_io  # noqa: E402

MMSEQS = os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mmseqs")


def probe(store, acc, contig, s, e):
    seqs = genome_io.read_fasta(os.path.join(store, acc + ".fna.gz"))
    cds = genome_io.read_cds(os.path.join(store, acc + ".gff.gz"))
    g = next((x for x in cds.get(contig, []) if x[0] == s and x[1] == e), None)
    if not g:
        near = [x for x in cds.get(contig, []) if x[1] > s - 50 and x[0] < e + 50]
        raise SystemExit(f"no Prodigal gene {s}-{e} on {contig}; near: {near}")
    p = cds_family.translate(cds_family.gene_nt(seqs, contig, g[0], g[1], g[2]))
    print(f">{acc}|{contig}|{g[0]}-{g[1]}|{g[2]}\n{p}")


def read_tax(path):
    tax = {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2:
                tax[f[0]] = f[1]
    return tax


def collect(prefix, probe_faa, listfile, proteome, taxfile, opts):
    store = opts["--store"]
    up, into = int(opts["--up"]), int(opts["--into"])
    with open(listfile, encoding="utf-8") as fh:
        accs = [ln.split("\t")[0].strip() for i, ln in enumerate(fh) if i and ln.strip()]
    if not os.path.exists(proteome):
        cds_family.proteome(store, listfile, proteome)
    names = [ln[1:].split()[0] for ln in open(probe_faa, encoding="ascii") if ln.startswith(">")]
    m8 = prefix + ".m8"
    if not os.path.exists(m8):
        with tempfile.TemporaryDirectory(prefix="leaders.", dir=os.path.dirname(os.path.abspath(prefix))) as tmp:
            subprocess.run([MMSEQS, "easy-search", probe_faa, proteome, m8 + ".part", tmp,
                            "-e", str(opts["--evalue"]), "--max-seqs", "100000", "-s", "7.5",
                            "--threads", str(opts["--threads"]),
                            "--format-output", "query,target,pident,alnlen,qcov,tcov,evalue,bits"],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.replace(m8 + ".part", m8)
    best, expected_up = {}, set()
    for ln in open(m8, encoding="ascii"):
        q, t, pid, alnlen, qcov, tcov, ev, bits = ln.rstrip("\n").split("\t")
        if q == names[0]:
            if float(qcov) < float(opts["--qcov"]):
                continue
            acc = t.split("|")[0]
            if acc not in best or float(bits) > float(best[acc][7]):
                best[acc] = (q, t, pid, alnlen, qcov, tcov, ev, bits)
        elif len(names) > 1 and q == names[1] and float(qcov) >= float(opts["--qcov"]):
            expected_up.add(t)
    tax = read_tax(taxfile)
    rows, nseq = [], 0
    with open(prefix + ".fa.part", "w", encoding="ascii") as fa:
        for acc in accs:
            if acc not in best:
                continue
            _, t, pid, _, qcov, _, ev, bits = best[acc]
            _, contig, span, strand = t.split("|")
            s, e = (int(x) for x in span.split("-"))
            genes = genome_io.read_cds(os.path.join(store, acc + ".gff.gz")).get(contig, [])
            seq = genome_io.read_fasta(os.path.join(store, acc + ".fna.gz"))[contig]
            if strand == "+":
                before = [g for g in genes if g[1] < s]
                nb = max(before, key=lambda g: g[1]) if before else None
                edge = nb[1] if nb else 0
                a, b = max(edge + 1, s - up), min(e, s - 1 + into)
                igr = s - edge - 1
                nt = seq[a - 1:b]
            else:
                after = [g for g in genes if g[0] > e]
                nb = min(after, key=lambda g: g[0]) if after else None
                edge = nb[0] if nb else len(seq) + 1
                a, b = max(s, e + 1 - into), min(edge - 1, e + up)
                igr = edge - e - 1
                nt = genome_io.revcomp(seq[a - 1:b])
            capped = igr > up
            nbid = f"{acc}|{contig}|{nb[0]}-{nb[1]}|{nb[2]}" if nb else ""
            same = "same" if nb and nb[2] == strand else ("opposite" if nb else "none")
            if len(nt) < into + 20:
                continue
            fa.write(f">{acc}|{contig}|{a}-{b}|{strand}\n{nt}\n")
            nseq += 1
            rows.append([acc, contig, s, e, strand, pid, qcov, ev, bits, igr, len(nt) - into,
                         int(capped), same, int(nbid in expected_up) if len(names) > 1 else "",
                         tax.get(acc, "")])
    os.replace(prefix + ".fa.part", prefix + ".fa")
    with open(prefix + ".tsv", "w", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "contig", "gene_start", "gene_end", "strand", "pident", "qcov",
                    "evalue", "bits", "igr_len", "leader_len", "capped", "upstream_strand",
                    "upstream_expected", "taxonomy"])
        w.writerows(rows)
    print(f"{prefix}: {nseq} leaders from {len(best)} of {len(accs)} genomes with the gene",
          file=sys.stderr)


def main():
    argv = sys.argv[1:]
    if argv[:1] == ["probe"] and len(argv) == 6:
        probe(argv[1], argv[2], argv[3], int(argv[4]), int(argv[5]))
        return
    if argv[:1] != ["collect"] or len(argv) < 6:
        raise SystemExit(__doc__)
    opts = {"--store": "", "--up": 300, "--into": 30, "--evalue": 1e-4, "--qcov": 0.5,
            "--threads": 3}
    rest = argv[1:]
    pos = []
    i = 0
    while i < len(rest):
        if rest[i] in opts:
            opts[rest[i]] = rest[i + 1]
            i += 2
        else:
            pos.append(rest[i])
            i += 1
    if len(pos) != 5 or not opts["--store"]:
        raise SystemExit(__doc__)
    collect(*pos, opts)


if __name__ == "__main__":
    main()
