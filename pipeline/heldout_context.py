#!/usr/bin/env python3
"""Where each held-out hit lies relative to homologs of a gene: a report beside
a held-out test's verdict, never instead of it (prereg/archaea/README.md).

Usage: heldout_context.py <test dir> <store> <probe.faa> [--threads N] [--evalue E] [--qcov F]

The held-out hits are the records of <test dir>/hits.fa other than QUERY. Their
names are acc|contig|from-to in genome coordinates, with to < from for a
minus-strand hit. In each hit's genome, the genes matching the probe's first
protein are found as leaders.py finds them. The proteins come from the genome's
Prodigal genes (cds_family.py). The search is mmseqs easy-search -s 7.5, with
E <= --evalue (default 1e-4), keeping hits that cover at least --qcov of the
probe (default 0.5).

For each hit, the report takes the matching gene on the hit's contig nearest
the hit. Its columns:
- same_strand: whether the gene is on the hit's strand;
- past_end: the distance in nt from the gene's 3' end to the hit's first
  position, along the gene's strand. 0 means the hit starts right after the
  gene's last base. A negative value means the hit starts inside the gene (or
  before it), by that many nt.
Hits whose genome has no matching gene, or none on the hit's contig, say so.

Writes <test dir>/context.tsv, plus the proteome, search and genome list it used
(context.faa, context.m8, context.list). Prints a summary.
"""
import csv
import os
import statistics
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cds_family  # noqa: E402


def span(name):
    acc, contig, ft = name.split("|")[:3]
    f, t = (int(x) for x in ft.split("/")[0].split("-"))
    return acc, contig, f, t


def main():
    argv = sys.argv[1:]
    opts = {"--threads": "2", "--evalue": "1e-4", "--qcov": "0.5"}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = argv.pop(0)
        else:
            pos.append(x)
    tdir, store, probe = pos
    hits = [ln[1:].split()[0] for ln in open(os.path.join(tdir, "hits.fa"), encoding="ascii")
            if ln.startswith(">") and ln[1:].split()[0] != "QUERY"]
    accs = sorted({span(h)[0] for h in hits})
    lst = os.path.join(tdir, "context.list")
    with open(lst, "w", encoding="ascii") as fh:
        fh.write("accession\n" + "".join(a + "\n" for a in accs))
    faa = os.path.join(tdir, "context.faa")
    if not os.path.exists(faa):
        cds_family.proteome(store, lst, faa)
    pname = next(ln[1:].split()[0] for ln in open(probe, encoding="ascii") if ln.startswith(">"))
    m8 = os.path.join(tdir, "context.m8")
    if not os.path.exists(m8):
        with tempfile.TemporaryDirectory(prefix="context.", dir=tdir) as tmp:
            subprocess.run([cds_family.MMSEQS, "easy-search", probe, faa, m8 + ".part", tmp,
                            "-e", opts["--evalue"], "--max-seqs", "100000", "-s", "7.5",
                            "--threads", opts["--threads"],
                            "--format-output", "query,target,pident,alnlen,qcov,tcov,evalue,bits"],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.replace(m8 + ".part", m8)
    genes = {}   # (acc, contig) -> [(start, end, strand, pident, qcov, evalue)]
    with_gene = set()
    for ln in open(m8, encoding="ascii"):
        q, t, pid, _, qcov, _, ev, _ = ln.rstrip("\n").split("\t")
        if q != pname or float(qcov) < float(opts["--qcov"]):
            continue
        acc, contig, se, st = t.split("|")
        s, e = (int(x) for x in se.split("-"))
        genes.setdefault((acc, contig), []).append((s, e, st, pid, qcov, ev))
        with_gene.add(acc)
    rows = []
    for h in hits:
        acc, contig, f, t = span(h)
        lo, hi = min(f, t), max(f, t)
        strand = "+" if t >= f else "-"
        near = None
        for s, e, st, pid, qcov, ev in genes.get((acc, contig), []):
            gap = max(0, max(s, lo) - min(e, hi))  # 0 if they overlap
            if near is None or gap < near[0]:
                near = (gap, s, e, st, pid, qcov, ev)
        if near is None:
            where = "no matching gene in the genome" if acc not in with_gene else "none on this contig"
            rows.append([h, acc, contig, f, t, strand, "", "", "", "", "", "", where])
            continue
        _, s, e, st, pid, qcov, ev = near
        past = lo - e - 1 if st == "+" else s - hi - 1
        rows.append([h, acc, contig, f, t, strand, f"{s}-{e}", st, pid, qcov, ev,
                     past, "same strand" if st == strand else "other strand"])
    out = os.path.join(tdir, "context.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["hit", "accession", "contig", "from", "to", "strand", "gene", "gene_strand",
                    "pident", "qcov", "evalue", "past_end", "where"])
        w.writerows(rows)
    same = [r[11] for r in rows if r[12] == "same strand"]
    print(f"{len(rows)} held-out hits in {len(accs)} genomes; {len(with_gene)} genomes have a matching "
          f"gene; nearest matching gene on the hit's contig and strand: {len(same)} hits"
          + (f", past_end median {statistics.median(same)} (range {min(same)} to {max(same)}), "
             f"{sum(1 for x in same if -60 <= x <= 150)} from 60 nt inside to 150 nt past its 3' end"
             if same else ""), file=sys.stderr)


if __name__ == "__main__":
    main()
