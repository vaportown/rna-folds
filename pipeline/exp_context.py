#!/usr/bin/env python3
"""Gene context of expanded homolog sets: what gene does each hit sit in front of?

Usage: exp_context.py <query dir> <NAME> <proteome.faa | genome store dir>
                      [--annot genes.tsv] [--tax tax.tsv] [--max-gap 500] [--threads 2]
                      [segment ids...]

For each expansion summary <query dir>/<NAME>/<id>.json (expand.py), the hits
of its last finished round are <NAME>/<id>/r<k>.fa, named
<accession>|<contig>|<A>-<B>/<from>-<to>: an IGR record from igr_db.py and the
hit's span inside it (from > to on the minus strand). Each hit is placed on its
genome and read in two orientations: "model", the orientation the segment was
expanded in, and "reverse". In each, the downstream gene is the first CDS on
the reading strand whose start codon lies 40 nt inside to --max-gap nt past the
hit's end (context.py's rule). Genes and proteins come from the proteome
(cds_family.py proteome; names <accession>|<contig>|<start>-<end>|<strand>) or,
given a directory, from the genome store's Prodigal GFFs and genomes, read only
for the genomes with hits. MMseqs2 clusters the downstream proteins (30%
identity, 50% coverage).

A riboswitch sits in front of the genes it controls, so its hits share a
downstream gene family in one orientation. Writes <query dir>/<NAME>.context.tsv
with one row per segment and orientation: hits, hits with a downstream gene,
the largest cluster's size and share, whether the query genome's own hit is in
it, and the query gene (RefSeq locus tag and product from --annot, the query's
genes.tsv, when given; its per-contig tables in the directory of the same name
without .genes.tsv, written by yield_stage1.sh, are used when present, so a
gene on one contig is not taken for one with the same end on another). With
--tax (accession, GTDB taxonomy), it also counts the genera among hits with a
downstream gene and among those in the largest cluster: hits from one genus
share their gene order whatever the RNA does, so a shared downstream gene
family is evidence only across genera.
"""
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402
from context import GeneIndex, translate  # noqa: E402

MMSEQS = shutil.which("mmseqs") or os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mmseqs")
HIT = re.compile(r"^(?P<acc>[^|]+)\|(?P<contig>[^|]+)\|(?P<A>\d+)-(?P<B>\d+)/(?P<f>\d+)-(?P<t>\d+)$")


def last_round_hits(qdir, name, seg):
    with open(os.path.join(qdir, name, seg + ".json"), encoding="utf-8") as fh:
        summary = json.load(fh)
    oks = [r for r in summary.get("rounds", []) if r.get("status") == "ok"]
    if not oks:
        return None
    fa = os.path.join(qdir, name, seg, "r%d.fa" % oks[-1]["round"])
    hits = []
    with open(fa, encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                m = HIT.match(line[1:].split()[0])
                if m:
                    a0 = int(m["A"])
                    ga, gb = a0 + int(m["f"]) - 1, a0 + int(m["t"]) - 1
                    hits.append((m["acc"], m["contig"], ga, gb))
    return hits


def main():
    argv = sys.argv[1:]
    opts = {"--max-gap": 500, "--threads": 2, "--annot": "", "--tax": ""}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = type(opts[x])(argv.pop(0))
        else:
            pos.append(x)
    qdir, name, faa = pos[:3]
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    edir = os.path.join(qdir, name)
    segs = pos[3:] or sorted(f[:-5] for f in os.listdir(edir) if f.endswith(".json"))
    hits = {}
    for seg in segs:
        h = last_round_hits(qdir, name, seg)
        if h:
            hits[seg] = h
    need = {(acc, contig) for h in hits.values() for acc, contig, _, _ in h}

    genes = defaultdict(list)                    # (acc, contig) -> [(s, e, strand)]
    store = faa if os.path.isdir(faa) else None
    if store:
        for acc in sorted({a for a, _ in need}):
            gff = os.path.join(store, acc + ".gff.gz")
            if os.path.exists(gff):
                for contig, cds in genome_io.read_cds(gff).items():
                    if (acc, contig) in need:
                        genes[(acc, contig)] = list(cds)
    else:
        with open(faa, encoding="ascii") as fh:
            for line in fh:
                if line[0] != ">":
                    continue
                acc, contig, span, st = line[1:].rstrip("\n").split("|")
                if (acc, contig) in need:
                    s, e = span.split("-")
                    genes[(acc, contig)].append((int(s), int(e), st))
    index = {k: GeneIndex(v) for k, v in genes.items()}

    down = {}                                    # (seg, i, orient) -> protein id
    for seg, h in hits.items():
        for i, (acc, contig, ga, gb) in enumerate(h):
            gi = index.get((acc, contig))
            if gi is None:
                continue
            for orient, (a, b) in (("model", (ga, gb)), ("reverse", (gb, ga))):
                g, _ = gi.downstream(a, b, opts["--max-gap"])
                if g:
                    down[(seg, i, orient)] = f"{acc}|{contig}|{g[0]}-{g[1]}|{g[2]}"
    wanted = set(down.values())
    out_faa = os.path.join(qdir, name + ".context.faa")
    if store:
        by_acc = defaultdict(list)
        for pid in wanted:
            by_acc[pid.split("|")[0]].append(pid)
        with open(out_faa, "w", encoding="ascii") as out:
            for acc, pids in sorted(by_acc.items()):
                seqs = genome_io.read_fasta(os.path.join(store, acc + ".fna.gz"))
                for pid in sorted(pids):
                    _, contig, span, st = pid.split("|")
                    s, e = (int(x) for x in span.split("-"))
                    nt = seqs[contig][s - 1:e]
                    if st == "-":
                        nt = genome_io.revcomp(nt)
                    out.write(f">{pid}\n{translate(nt)}\n")
    else:
        with open(faa, encoding="ascii") as fh, open(out_faa, "w", encoding="ascii") as out:
            keep = False
            for line in fh:
                if line[0] == ">":
                    keep = line[1:].rstrip("\n") in wanted
                if keep:
                    out.write(line)
    tmp = os.path.join(qdir, name + ".context.tmp")
    pre = os.path.join(qdir, name + ".context.mmseqs")
    cluster = {}
    if wanted:  # a wave whose expansions all failed or were gated has no proteins
        subprocess.run([MMSEQS, "easy-cluster", out_faa, pre, tmp, "--min-seq-id", "0.3", "-c", "0.5",
                        "--threads", str(opts["--threads"]), "-v", "1"], check=True)
        shutil.rmtree(tmp, ignore_errors=True)
        with open(pre + "_cluster.tsv", encoding="ascii") as fh:
            for line in fh:
                rep, mem = line.split()
                cluster[mem] = rep

    by_stop = {}  # (contig or None, strand, stop) -> annotation row
    if opts["--annot"]:
        tables = [(None, opts["--annot"])]
        cdir = opts["--annot"][: -len(".genes.tsv")] if opts["--annot"].endswith(".genes.tsv") else ""
        if cdir and os.path.isdir(cdir):
            per = sorted(f for f in os.listdir(cdir) if f.endswith(".genes.tsv"))
            if per:
                tables = [(f[: -len(".genes.tsv")], os.path.join(cdir, f)) for f in per]
        for contig, path in tables:
            with open(path, encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r["kind"] == "CDS":
                        stop = int(r["end"]) if r["strand"] == "+" else int(r["start"])
                        by_stop[(contig, r["strand"], stop)] = r

    def refseq(pid):
        _, contig, span, st = pid.split("|")
        s, e = (int(x) for x in span.split("-"))
        stop = e if st == "+" else s
        return by_stop.get((contig, st, stop)) or by_stop.get((None, st, stop), {})

    genus = {}
    if opts["--tax"]:
        with open(opts["--tax"], encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    g = next((x for x in f[1].split(";") if x.startswith("g__")), "")
                    genus[f[0]] = g if len(g) > 3 else "g__?" + f[0]

    def n_genera(accs):
        return len({genus.get(a, "g__?" + a) for a in accs})

    fields = ["segment", "orient", "hits", "with_gene", "top_n", "top_share", "clusters",
              "query_hit", "query_in_top", "query_locus", "query_product", "top_rep"]
    if genus:
        fields += ["genera", "top_genera"]
    rows = 0
    with open(os.path.join(qdir, name + ".context.tsv"), "w", encoding="utf-8") as fh:
        fh.write("\t".join(fields) + "\n")
        for seg, h in hits.items():
            qi = next((i for i, x in enumerate(h) if x[0] == chrom), None)
            for orient in ("model", "reverse"):
                idx = [i for i in range(len(h)) if (seg, i, orient) in down]
                clus = [cluster.get(down[(seg, i, orient)]) for i in idx]
                cnt = Counter(c for c in clus if c)
                top, topn = cnt.most_common(1)[0] if cnt else ("", 0)
                qp = down.get((seg, qi, orient)) if qi is not None else None
                r = refseq(qp) if qp else {}
                row = [seg, orient, len(h), len(clus), topn,
                       round(topn / len(clus), 3) if clus else "", len(cnt),
                       int(qi is not None), int(bool(qp) and cluster.get(qp) == top),
                       r.get("locus_tag", ""), r.get("product", ""), top]
                if genus:
                    row += [n_genera(h[i][0] for i in idx),
                            n_genera(h[i][0] for i, c in zip(idx, clus) if c and c == top)]
                fh.write("\t".join(str(x) for x in row) + "\n")
                rows += 1
    print(f"{qdir}: gene context for {len(hits)} expanded segments ({rows} rows), "
          f"{len(wanted)} downstream proteins, {len(set(cluster.values()))} clusters",
          file=sys.stderr)


if __name__ == "__main__":
    main()
