#!/usr/bin/env python3
"""Negative controls: conserved windows inside protein-coding genes.

Usage: cds_controls.py pick <query dir> <genome store> <n> <window> [seed]
       cds_controls.py collect <query dir> <genome store> [--min-species 4] [--flank 15]

pick:    choose <n> random query CDS of at least 3 x <window> nt and write the
         middle <window> nt of each, in the gene's orientation, to
         <query dir>/cdsctl/windows.fa and windows.tsv.
collect: after BLAST of windows.fa against db/neighbors (cdsctl/hits.tsv.gz),
         take each species' best hit, map the window ends through it, add
         --flank nt, and write cdsctl/seg/<id>.fa plus cdsctl/segments.tsv in
         the layout align_segments.py reads. Windows hit by fewer than
         --min-species species are dropped.
"""
import csv
import gzip
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402


def pick(qdir, store, n, window, seed):
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    seqs = genome_io.read_fasta(os.path.join(store, chrom + ".fna.gz"))
    cds = genome_io.read_cds(os.path.join(store, chrom + ".gff.gz"))
    pool = [(c, s, e, st) for c, gs in cds.items() for s, e, st in gs if e - s + 1 >= 3 * window]
    rng = random.Random(seed)
    rng.shuffle(pool)
    out = os.path.join(qdir, "cdsctl")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "windows.fa"), "w", encoding="ascii") as fa, \
            open(os.path.join(out, "windows.tsv"), "w", encoding="utf-8") as tsv:
        tsv.write("id\tcontig\tstart\tend\tstrand\n")
        for i, (c, s, e, st) in enumerate(pool[:n], 1):
            mid = (s + e) // 2
            a, b = mid - window // 2, mid - window // 2 + window - 1
            sub = seqs[c][a - 1:b]
            if st == "-":
                sub = genome_io.revcomp(sub)
            wid = f"c{i:05d}"
            tsv.write(f"{wid}\t{c}\t{a}\t{b}\t{st}\n")
            fa.write(f">{wid}\n{sub}\n")
    print(f"{out}: {min(n, len(pool))} windows from {len(pool)} long CDS", file=sys.stderr)


def collect(qdir, store, min_sp, flank):
    out = os.path.join(qdir, "cdsctl")
    chrom = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().strip()
    wins = {r["id"]: r for r in csv.DictReader(open(os.path.join(out, "windows.tsv"),
                                                    encoding="utf-8"), delimiter="\t")}
    contigs = {r["id"]: r for r in csv.DictReader(open(os.path.join(qdir, "db", "contigs.tsv"),
                                                       encoding="utf-8"), delimiter="\t")}
    best = defaultdict(dict)   # window -> asm -> hit
    with gzip.open(os.path.join(out, "hits.tsv.gz"), "rt", encoding="ascii") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            w, cid = f[0], f[1]
            asm = contigs[cid]["assembly"]
            h = {"cid": cid, "qs": int(f[4]), "qe": int(f[5]), "ss": int(f[6]),
                 "se": int(f[7]), "bits": float(f[9])}
            if asm not in best[w] or h["bits"] > best[w][asm]["bits"]:
                best[w][asm] = h
    qseqs = genome_io.read_fasta(os.path.join(store, chrom + ".fna.gz"))
    requests = defaultdict(list)
    keep = []
    for w, by in best.items():
        if len(by) < min_sp:
            continue
        L = int(wins[w]["end"]) - int(wins[w]["start"]) + 1
        keep.append(w)
        for asm, h in by.items():
            slope = (h["se"] - h["ss"]) / max(1, h["qe"] - h["qs"])
            s_a = round(h["ss"] + (1 - h["qs"]) * slope)
            s_b = round(h["ss"] + (L - h["qs"]) * slope)
            strand = "+" if h["se"] >= h["ss"] else "-"
            requests[asm].append((w, contigs[h["cid"]]["contig"],
                                  min(s_a, s_b) - flank, max(s_a, s_b) + flank, strand))
    seqs = defaultdict(list)
    for w in keep:
        r = wins[w]
        c, a, b = r["contig"], int(r["start"]) - flank, int(r["end"]) + flank
        sub = qseqs[c][max(0, a - 1):b]
        name = f"{c}/{a}-{b}"
        if r["strand"] == "-":
            sub, name = genome_io.revcomp(sub), f"{c}/{b}-{a}"
        seqs[w].append((name, sub))
    for asm, reqs in requests.items():
        g = genome_io.read_fasta(os.path.join(store, asm + ".fna.gz"))
        for w, contig, lo, hi, strand in reqs:
            s = g.get(contig)
            if s is None:
                continue
            lo, hi = max(1, lo), min(len(s), hi)
            if hi - lo < 20:
                continue
            sub, name = s[lo - 1:hi], f"{contig}/{lo}-{hi}"
            if strand == "-":
                sub, name = genome_io.revcomp(sub), f"{contig}/{hi}-{lo}"
            seqs[w].append((name, sub))
    os.makedirs(os.path.join(out, "seg"), exist_ok=True)
    with open(os.path.join(out, "segments.tsv"), "w", encoding="utf-8") as tsv:
        tsv.write("segment\tspecies\tunique_seqs\n")
        for w in keep:
            seen, recs = set(), []
            for name, s in seqs[w]:
                s = s.replace("T", "U")
                if s not in seen:
                    seen.add(s)
                    recs.append((name, s))
            with open(os.path.join(out, "seg", w + ".fa"), "w", encoding="ascii") as fh:
                for name, s in recs:
                    fh.write(f">{name}\n{s}\n")
            tsv.write(f"{w}\t{len(best[w])}\t{len(recs)}\n")
    print(f"{out}: {len(keep)} of {len(wins)} windows hit by >= {min_sp} species", file=sys.stderr)


def main():
    cmd = sys.argv[1]
    if cmd == "pick":
        qdir, store, n, window = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
        seed = int(sys.argv[6]) if len(sys.argv) > 6 else 20261130
        pick(qdir, store, n, window, seed)
    elif cmd == "collect":
        argv = sys.argv[2:]
        opts = {"--min-species": 4, "--flank": 15}
        pos = []
        while argv:
            a = argv.pop(0)
            if a in opts:
                opts[a] = int(argv.pop(0))
            else:
                pos.append(a)
        collect(pos[0], pos[1], opts["--min-species"], opts["--flank"])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
