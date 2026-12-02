#!/usr/bin/env python3
"""Find conserved intergenic segments of a query genome and collect homologs.

Usage: segments.py <query dir> <igr dir> <genome store> [--min-species 4]
                   [--min-len 40] [--merge-gap 10] [--flank 15]

Inputs in <query dir>: chrom.txt, hits.tsv.gz (BLAST of the query IGRs),
db/contigs.tsv, neighbors.tsv. Neighbour genes come from <store>/<acc>.gff.gz.

A hit counts as intergenic when less than half of its subject interval lies in
a Prodigal CDS. A segment is a run of IGR positions covered by intergenic hits
from at least --min-species neighbour species (gaps up to --merge-gap merged,
at least --min-len nt). For each segment one homolog per species is taken from
that species' best-scoring intergenic hit, with the segment ends mapped through
the hit and --flank nt added on both sides.

Outputs: <query dir>/segments.tsv and <query dir>/seg/<segment id>.fa. IGRs
between genes on opposite strands get both orientations (ids ending _f, _r).
"""
import csv
import gzip
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genome_io  # noqa: E402

STRATA = ("genus", "family", "order", "class")


def load_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def orientations(typ):
    if typ in ("++", "e+", "+e"):
        return ["+"]
    if typ in ("--", "-e", "e-"):
        return ["-"]
    return ["+", "-"]


def genus_of(tax):
    for part in tax.split(";"):
        if part.startswith("g__"):
            return part[3:] or tax
    return tax


def main():
    argv = sys.argv[1:]
    opts = {"--min-species": 4, "--min-len": 40, "--merge-gap": 10, "--flank": 15}
    pos = []
    while argv:
        a = argv.pop(0)
        if a in opts:
            opts[a] = int(argv.pop(0))
        else:
            pos.append(a)
    qdir, igr_dir, store = pos
    min_sp, min_len, gap, flank = (opts["--min-species"], opts["--min-len"],
                                   opts["--merge-gap"], opts["--flank"])
    with open(os.path.join(qdir, "chrom.txt"), encoding="utf-8") as fh:
        chrom = fh.read().strip()
    igrs = {r["id"]: r for r in load_tsv(os.path.join(igr_dir, chrom + ".igr.tsv"))}
    contigs = {r["id"]: r for r in load_tsv(os.path.join(qdir, "db", "contigs.tsv"))}
    nbs = {r["accession"]: r for r in load_tsv(os.path.join(qdir, "neighbors.tsv"))}

    # --- hits grouped by query IGR, then by subject assembly
    hits = defaultdict(lambda: defaultdict(list))
    with gzip.open(os.path.join(qdir, "hits.tsv.gz"), "rt", encoding="ascii") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            q, cid = f[0], f[1]
            asm = contigs[cid]["assembly"]
            qs, qe, ss, se = int(f[4]), int(f[5]), int(f[6]), int(f[7])
            hits[q][asm].append({"cid": cid, "pid": float(f[2]), "qs": qs, "qe": qe,
                                 "ss": ss, "se": se, "e": float(f[8]), "bits": float(f[9])})

    # --- coding fraction of every hit in its subject genome
    cds_cache = {}

    def cds_index(asm, contig):
        if asm not in cds_cache:
            path = os.path.join(store, asm + ".gff.gz")
            cds_cache[asm] = genome_io.read_cds(path) if os.path.exists(path) else None
        genes = cds_cache[asm]
        if genes is None:
            return None
        key = (asm, contig)
        if key not in cds_cache:
            cds_cache[key] = genome_io.CdsIndex(genes.get(contig, []))
        return cds_cache[key]

    no_gff = set()
    for q in hits:
        for asm, hs in hits[q].items():
            for h in hs:
                contig = contigs[h["cid"]]["contig"]
                idx = cds_index(asm, contig)
                a, b = min(h["ss"], h["se"]), max(h["ss"], h["se"])
                if idx is None:
                    h["coding"] = None
                    no_gff.add(asm)
                else:
                    h["coding"] = idx.coding_bp(a, b) / (b - a + 1)

    # --- segments
    segs = []
    for q in sorted(hits):
        ig = igrs[q]
        fs, fe = int(ig["fstart"]), int(ig["fend"])
        L = fe - fs + 1
        diff = [0] * (L + 3)
        for asm, hs in hits[q].items():
            ivs = sorted((min(h["qs"], h["qe"]), max(h["qs"], h["qe"])) for h in hs
                         if h["coding"] is None or h["coding"] < 0.5)
            merged_iv = []
            for s0, e0 in ivs:
                if merged_iv and s0 <= merged_iv[-1][1] + 1:
                    merged_iv[-1][1] = max(merged_iv[-1][1], e0)
                else:
                    merged_iv.append([s0, e0])
            for s0, e0 in merged_iv:   # one count per species per position
                diff[s0] += 1
                diff[e0 + 1] -= 1
        cov, run = [0] * (L + 2), 0
        for p in range(1, L + 1):
            run += diff[p]
            cov[p] = run
        runs, start = [], None
        for p in range(1, L + 2):
            if p <= L and cov[p] >= min_sp:
                if start is None:
                    start = p
            elif start is not None:
                runs.append([start, p - 1])
                start = None
        merged = []
        for r in runs:
            if merged and r[0] - merged[-1][1] - 1 <= gap:
                merged[-1][1] = r[1]
            else:
                merged.append(r)
        for a, b in merged:
            if b - a + 1 >= min_len:
                segs.append((q, a, b, max(cov[a:b + 1])))

    # --- homolog choice per segment and species
    requests = defaultdict(list)   # asm -> [(seg key, contig, lo, hi, strand)]
    rows = []
    os.makedirs(os.path.join(qdir, "seg"), exist_ok=True)
    for q, a, b, maxcov in segs:
        ig = igrs[q]
        fs = int(ig["fstart"])
        g_a, g_b = fs + a - 1, fs + b - 1
        seg_id = f"{q}_{g_a}_{g_b}"
        members, coding_like, pids = [], 0, []
        strata = defaultdict(int)
        genera = set()
        for asm, hs in hits[q].items():
            over = [h for h in hs if min(h["qe"], b) - max(h["qs"], a) + 1 >= min(30, b - a + 1)]
            if not over:
                continue
            inter = [h for h in over if h["coding"] is None or h["coding"] < 0.5]
            if not inter:
                coding_like += 1
                continue
            h = max(inter, key=lambda x: x["bits"])
            # map segment ends through the hit (subject coordinates)
            slope = (h["se"] - h["ss"]) / max(1, h["qe"] - h["qs"])
            s_a = round(h["ss"] + (a - h["qs"]) * slope)
            s_b = round(h["ss"] + (b - h["qs"]) * slope)
            strand = "+" if h["se"] >= h["ss"] else "-"
            lo, hi = min(s_a, s_b) - flank, max(s_a, s_b) + flank
            contig = contigs[h["cid"]]["contig"]
            members.append(asm)
            requests[asm].append((seg_id, contig, lo, hi, strand))
            pids.append(h["pid"])
            nb = nbs.get(asm, {})
            strata[nb.get("stratum", "?")] += 1
            genera.add(genus_of(nb.get("taxonomy", asm)))
        row = {"segment": seg_id, "igr": q, "contig": ig["contig"], "igr_start": ig["start"],
               "igr_end": ig["end"], "igr_type": ig["type"], "start": g_a, "end": g_b,
               "length": g_b - g_a + 1, "max_cov": maxcov, "species": len(members),
               "genera": len(genera), "coding_like": coding_like,
               "median_pid": round(statistics.median(pids), 1) if pids else ""}
        for s in STRATA:
            row[s] = strata.get(s, 0)
        rows.append(row)

    # --- extract sequences, one genome at a time
    seqs = defaultdict(list)       # seg id -> [(name, seq)]
    qgen = genome_io.read_fasta(os.path.join(store, chrom + ".fna.gz"))
    for r in rows:
        qs_ = qgen[r["contig"]]
        lo, hi = max(1, r["start"] - flank), min(len(qs_), r["end"] + flank)
        seqs[r["segment"]].append((f"{r['contig']}/{lo}-{hi}", qs_[lo - 1:hi]))
    for asm, reqs in requests.items():
        g = genome_io.read_fasta(os.path.join(store, asm + ".fna.gz"))
        for seg_id, contig, lo, hi, strand in reqs:
            s = g.get(contig)
            if s is None:
                continue
            lo, hi = max(1, lo), min(len(s), hi)
            if hi - lo < 20:
                continue
            sub = s[lo - 1:hi]
            name = f"{contig}/{lo}-{hi}"
            if strand == "-":
                sub, name = genome_io.revcomp(sub), f"{contig}/{hi}-{lo}"
            seqs[seg_id].append((name, sub))

    out_rows = []
    for r in rows:
        for o in orientations(r["igr_type"]):
            sid = r["segment"] + ("" if len(orientations(r["igr_type"])) == 1
                                  else ("_f" if o == "+" else "_r"))
            seen, recs = set(), []
            for name, s in seqs[r["segment"]]:
                if o == "-":
                    s = genome_io.revcomp(s)
                    lo, hi = name.rsplit("/", 1)[1].split("-")
                    name = name.rsplit("/", 1)[0] + f"/{hi}-{lo}"
                s = s.replace("T", "U")
                if s in seen:
                    continue
                seen.add(s)
                recs.append((name, s))
            with open(os.path.join(qdir, "seg", sid + ".fa"), "w", encoding="ascii") as fh:
                for name, s in recs:
                    fh.write(f">{name}\n{s}\n")
            rr = dict(r)
            rr.update(segment=sid, strand=o, unique_seqs=len(recs))
            out_rows.append(rr)
    fields = ["segment", "igr", "contig", "igr_start", "igr_end", "igr_type", "strand",
              "start", "end", "length", "max_cov", "species", "unique_seqs", "genera",
              "genus", "family", "order", "class", "coding_like", "median_pid"]
    with open(os.path.join(qdir, "segments.tsv"), "w", encoding="utf-8") as fh:
        fh.write("\t".join(fields) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[k]) for k in fields) + "\n")
    print(f"{qdir}: {len(hits)} IGRs with hits, {len(rows)} segments, "
          f"{len(out_rows)} oriented; neighbours without genes: {len(no_gff)}", file=sys.stderr)


if __name__ == "__main__":
    main()
