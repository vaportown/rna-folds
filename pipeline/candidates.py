#!/usr/bin/env python3
"""Candidate table: expanded segments with their covariation level, gene context
and known-RNA overlaps.

Usage: candidates.py <root> <out.tsv> <query dir>... [--exp NAME]

<root> holds igr/ and rfam/ (data/yield or data/recall). For each query dir the
expansion results are <query dir>/<NAME>/<id>.json (expand.py); without --exp,
NAME is the query's one exp_* directory. Per expanded segment the table gives:

- its BLAST-stage breadth and rank (tier2.txt, when present);
- the last round's homolog set (sequences, genera, phyla, identity) and the
  levels of its all-pairs test and of the CaCoFold structure (evaluate.py's
  rule: L3 = at least 3 significant pairs with a stacked helix);
- the Rfam control families (66 models, rfam/<chrom>.ctl.tbl) its span
  overlaps by 20 nt or more on the same contig, and the full-Rfam hits of its
  query sequence (<query dir>/rfam_full.tbl, rfam_full.py --exp NAME);
- annot_rna: the RNA genes of the query's NCBI annotation (tRNA, rRNA, tmRNA,
  ncRNA and other *RNA features of annot/<chrom>/<contig>.genes.tsv, or
  annot/<contig>.genes.tsv) that its span overlaps by 20 nt or more, as
  kind:product. tRNAscan-SE, which the annotation uses, finds tRNAs that Rfam's
  tRNA models score too low: in O. oeni a family of six tRNA genes (three
  tRNA-Ser, three tRNA-Xxx) reached L3 while its best Rfam score was E = 1.6e-5
  (tRNA-Sec);
- gene context from <query dir>/<NAME>.context.tsv (exp_context.py --tax), in
  the orientation whose largest downstream-gene cluster spans the most genera,
  and gene_share: the share of hits with a downstream gene, in the orientation
  where it is larger;
- three checks for the hairpin elements that covary without being structured
  RNAs, from the last round's search table and alignment:
  - copies: hits of the round's model (E <= 1e-5, overlapping hits on either
    strand merged) in the query genome, and their mean per genome with hits.
    Repeated elements (REP, BIME and the like) have tens of copies per genome;
    a riboswitch usually has one to a few.
  - helices: the significant pairs (CaCoFold structure pairs when folded,
    else the all-pairs list) grouped into stacks (pairs at most 3 columns apart
    on both sides, nested); helices2 counts stacks with 2 or more.
  - term: the share of aligned sequences with an intrinsic-terminator tail at
    the main helix (the stack with most pairs, extended to its full stem in
    the CaCoFold structure): at least 4 U in the 8 nt after the stem, or at
    least 4 A in the 8 nt before it (the same tail read on the other strand).
- trna_share, trna_family, trna_part: the share of the last round's hits that
  lie on a tRNA, tRNA-Sec or tmRNA gene found by Rfam's models in their
  intergenic records, the family most of them lie on and the part of it they
  cover (<query dir>/<NAME>.trna.tsv, trna_check.py; empty when the check has
  not run).
- the second-look columns of <query dir>/<NAME>.triage.tsv (triage.py), empty
  when it has not run: RNAcode's p-value and frame, H/ACA and C/D boxes, and the
  distances from the query segment to the nearest rRNA gene, tRNA or tmRNA
  gene and transposase, integrase or other mobile-element gene, and its
  largest overlap with an annotated CDS. flags lists what they say against a
  structured-RNA reading: "coding" when RNAcode's p is below CODING_P, "CDS"
  when the segment overlaps an annotated CDS by CDS_OVERLAP nt or more, "guide"
  when the query is an archaeon (<root>/tax.tsv) with an H/ACA box or both C/D
  boxes, and "rRNA" or "mobile" when such a gene lies within NEAR nt (pre-rRNA
  leader and trailer helices, transposon ends, attachment sites). Flags do not
  change the class.

A segment is a candidate when either test reaches L3, it overlaps no control
family or annotated RNA gene and full Rfam has no hit on it. A candidate is
"trna" when half or more of its hits lie on tRNA or tmRNA genes: attachment
sites of integrative elements and tRNA-derived repeats, whose covariation is
the tRNA's (in Coraliomargarita, 138 of the 145 hits of a 62-nt T-arm and
acceptor-stem piece next to an integrase gene lie on the 3' ends of tRNA
genes). Otherwise it is "repeat" when the mean is 3 or more and either the
query genome holds 5 or more copies or the mean is 5 or more, unless
gene_share is 0.8 or more and its largest
downstream gene family spans 3 or more genera (ctx_top_genera); it is
"terminator" when its only supported stack is the main helix and term is 0.5 or
more; the rest are "structured". The exception keeps multi-copy cis-regulatory
RNAs out of the repeat class: in O. oeni, eight T-box segments with 5 to 7
copies in the genome had shares of 0.98 to 1.00 in one orientation and top
families in 25 to 56 genera, against shares of 0.29 to 0.50 for the seven
repeats of Thioalkalivibrio and D. mccartyi (a hit placed at random in an
intergenic region has a downstream gene in a given orientation about half the
time). The family test was added for a repeat family of Coraliomargarita (12 to
17 copies per genome, shares 0.81 to 0.90) whose downstream genes differ in
every genus (top family in 1 genus). The mean alone was added for two
Tichowtungia segments with 3 and 4 copies in the query but 8.2 and 7.8 per
genome among their homologs, which share a 39-nt core of two inverted
palindromes (97% identical over it), the shape of a REPIN. Of 61 known RNAs at
L3 in recall genomes 34, 45 and 65 and the first waves of Caldilinea,
Coraliomargarita, Methylacidiphilum and Tichowtungia, three D. mccartyi T-boxes
(3 copies, means 7.1 to 7.6) meet it, and the exception spares all three.
The table is sorted with candidates first, structured ones before the others,
unflagged ones before flagged ones, then by level and by the genera of the
shared downstream gene.
"""
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import exp_view, level, ss_pairs  # noqa: E402
from triage import CODING_P  # noqa: E402

GENE_SHARE = 0.8  # a repeat's hits sit in front of genes less often than this
CTX_GENERA = 3  # ... or in front of genes of no family shared by this many genera
TRNA_SHARE = 0.5  # a tRNA-derived element: this share of its hits on tRNA/tmRNA genes
NEAR = 500  # an rRNA or mobile-element gene this close to the query segment is flagged
CDS_OVERLAP = 30  # ... and an annotated CDS overlapping it by this many nt
TRIAGE = ["rnacode_p", "rnacode_frame", "haca_boxes", "cd_boxes", "rrna_dist", "rrna", "trna_dist",
          "mobile_dist", "mobile_product", "cds_overlap", "cds_product"]


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def flags_of(tr, archaeon):
    out = []
    if num(tr.get("rnacode_p"), 1.0) < CODING_P:  # triage.py's cut, 1e-4
        out.append("coding")
    if num(tr.get("cds_overlap"), 0) >= CDS_OVERLAP:
        out.append("CDS")
    if archaeon and (num(tr.get("haca_boxes"), 0) >= 1 or tr.get("cd_boxes") == "CD"):
        out.append("guide")
    if num(tr.get("rrna_dist"), NEAR + 1) <= NEAR:
        out.append("rRNA")
    if num(tr.get("mobile_dist"), NEAR + 1) <= NEAR:
        out.append("mobile")
    return ",".join(out)


def rna_genes(root, chrom, contig, cache):
    """(start, end, kind:product) of the annotated RNA genes on one contig."""
    if (chrom, contig) not in cache:
        rows = []
        for p in (os.path.join(root, "annot", chrom, contig + ".genes.tsv"),
                  os.path.join(root, "annot", contig + ".genes.tsv")):
            if os.path.exists(p):
                with open(p, encoding="utf-8") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        if r["kind"].endswith("RNA"):
                            label = r["kind"] + ":" + (r.get("product") or r.get("gene") or "")
                            rows.append((int(r["start"]), int(r["end"]), label.replace(",", ";")))
                break
        cache[(chrom, contig)] = rows
    return cache[(chrom, contig)]


def overlap(a1, b1, a2, b2):
    return min(b1, b2) - max(a1, a2) + 1


def tbl_rows(path):
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if line.startswith("#") or len(f) < 20 or f[19] == "=":
                continue
            yield f


def parse_pairs(text, starred):
    out = []
    for item in (text or "").split(","):
        if ":" not in item or (starred and not item.endswith("*")):
            continue
        i, j = item.split(":")[0].split("-")
        out.append((int(i), int(j)))
    return out


def stacks(pairs):
    groups = []
    for i, j in sorted(pairs):
        for g in groups:
            if any(abs(i - a) <= 3 and abs(j - b) <= 3 and (i - a) * (b - j) >= 0 for a, b in g):
                g.append((i, j))
                break
        else:
            groups.append([(i, j)])
    return groups


def full_stem(helix, pt):
    """Extend a stack outward along the CaCoFold structure (bulges up to 2 nt)."""
    i, j = min(p[0] for p in helix), max(p[1] for p in helix)
    if pt.get(i) != j:
        return i, j
    while True:
        nxt = None
        for di in range(1, 4):
            for dj in range(1, 4):
                if di + dj <= 4 and pt.get(i - di) == j + dj:
                    nxt = (i - di, j + dj)
                    break
            if nxt:
                break
        if not nxt:
            return i, j
        i, j = nxt


def read_sto(path):
    seqs, order = {}, []
    with open(path, encoding="ascii") as fh:
        for line in fh:
            if not line.strip() or line[0] in "#/":
                continue
            f = line.split()
            if len(f) < 2:
                continue
            if f[0] not in seqs:
                seqs[f[0]] = []
                order.append(f[0])
            seqs[f[0]].append(f[1])
    return [(n, "".join(seqs[n]).upper().replace("T", "U")) for n in order]


def term_share(aln, i, j):
    """Share of sequences with >= 4 U in 8 nt after column j or >= 4 A in 8 nt before i."""
    n = hit = 0
    for _, s in aln:
        after = [c for c in s[j:] if c.isalpha()][:8]
        before = [c for c in s[:i - 1] if c.isalpha()][-8:]
        if len(after) < 8 and len(before) < 8:
            continue
        n += 1
        hit += after.count("U") >= 4 or before.count("A") >= 4
    return round(hit / n, 2) if n else ""


def copies(tbl, chrom, evalue=1e-5):
    spans = {}
    if not os.path.exists(tbl):
        return "", ""
    for f in tbl_rows_any(tbl):
        if float(f[15]) > evalue:
            continue
        a, b = sorted((int(f[7]), int(f[8])))
        spans.setdefault(f[0], []).append((a, b))
    per = {}
    for target, iv in spans.items():
        iv.sort()
        merged = 0
        end = -1
        for a, b in iv:
            if a > end:
                merged += 1
            end = max(end, b)
        acc = target.split("|")[0]
        per[acc] = per.get(acc, 0) + merged
    if not per:
        return 0, ""
    return per.get(chrom, 0), round(sum(per.values()) / len(per), 1)


def tbl_rows_any(path):
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if not line.startswith("#") and len(f) >= 16:
                yield f


def features(rdir, x, xf, chrom):
    """helices, helices2, term share, query copies, mean copies for one expansion."""
    k = x.get("round")
    if xf and xf.get("status") == "ok":
        pairs = parse_pairs(xf.get("pairs"), True)
        pt = ss_pairs(xf.get("ss"))
    else:
        pairs = parse_pairs(x.get("pairs"), False)
        pt = {}
    groups = stacks(pairs)
    h2 = sum(len(g) >= 2 for g in groups)
    term = ""
    sto = os.path.join(rdir, f"r{k}.sto")
    if groups and os.path.exists(sto):
        main = max(groups, key=len)
        i, j = full_stem(main, pt)
        term = term_share(read_sto(sto), i, j)
    qc, mc = copies(os.path.join(rdir, f"r{k}.tbl"), chrom)
    return len(groups), h2, term, qc, mc


def exp_dir(qdir, name):
    if name:
        return name
    dirs = [d for d in os.listdir(qdir) if d.startswith("exp_")
            and os.path.isdir(os.path.join(qdir, d))]
    if len(dirs) != 1:
        sys.exit(f"{qdir}: expected one exp_* directory, found {dirs}; pass --exp")
    return dirs[0]


def main():
    argv = sys.argv[1:]
    name, pos = "", []
    while argv:
        x = argv.pop(0)
        if x == "--exp":
            name = argv.pop(0)
        else:
            pos.append(x)
    root, out, qdirs = pos[0], pos[1], pos[2:]
    head = ["query", "segment", "rank", "contig", "start", "end", "length", "igr_type",
            "blast_genera", "seqs", "genera", "families", "phyla", "avgid", "sig_all",
            "stacked", "level", "fold_sig_bp", "fold_expected", "fold_level", "control",
            "annot_rna", "rfam_full", "ctx_orient", "ctx_genera", "ctx_top_genera", "ctx_top_share",
            "gene_share", "query_locus", "query_product", "helices", "helices2", "term",
            "q_copies", "mean_copies", "candidate", "class", "fold_ss",
            "trna_share", "trna_family", "trna_part"] + TRIAGE + ["flags"]
    rows, annot = [], {}
    domain = {}
    tax = os.path.join(root, "tax.tsv")
    if os.path.exists(tax):
        with open(tax, encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    domain[f[0]] = f[1].split(";")[0]
    for qdir in qdirs:
        qname = os.path.basename(qdir.rstrip("/"))
        ename = exp_dir(qdir, name)
        with open(os.path.join(qdir, "chrom.txt"), encoding="utf-8") as fh:
            chrom = fh.read().strip()
        with open(os.path.join(root, "igr", chrom + ".igr.tsv"), encoding="utf-8") as fh:
            igrs = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        ctl = []
        ctl_tbl = os.path.join(root, "rfam", chrom + ".ctl.tbl")
        # Stage 1 writes it beside igr/<chrom>.igr.tsv (cmscan --tblout, so even
        # with no hits it exists). Without it the control column would be
        # silently empty, so stop as the IGR table's open() does. (2026-12-01: a
        # copy of the inputs to another machine left both out.)
        if not os.path.exists(ctl_tbl):
            sys.exit(f"candidates.py: {ctl_tbl} is missing")
        for f in tbl_rows(ctl_tbl):
            ig = igrs[f[3]]
            fs = int(ig["fstart"])
            a, b = sorted((int(f[9]), int(f[10])))
            ctl.append((f[1], ig["contig"], fs + a - 1, fs + b - 1))
        full = {}
        for f in tbl_rows(os.path.join(qdir, "rfam_full.tbl")):
            b = f[3][:-2] if f[3].endswith(("_f", "_r")) else f[3]
            full.setdefault(b, set()).add(f[1])
        with open(os.path.join(qdir, "segments.tsv"), encoding="utf-8") as fh:
            segs = {r["segment"]: r for r in csv.DictReader(fh, delimiter="\t")}
        rank = {}
        t2 = os.path.join(qdir, "tier2.txt")
        if os.path.exists(t2):
            with open(t2, encoding="utf-8") as fh:
                rank = {line.strip(): i + 1 for i, line in enumerate(fh) if line.strip()}
        ctx, gshare = {}, {}
        cf = os.path.join(qdir, ename + ".context.tsv")
        if os.path.exists(cf):
            with open(cf, encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    key = (int(r.get("top_genera") or 0), int(r.get("top_n") or 0))
                    old = ctx.get(r["segment"])
                    if old is None or key > old[0]:
                        ctx[r["segment"]] = (key, r)
                    hits = int(r.get("hits") or 0)
                    if hits:
                        share = int(r.get("with_gene") or 0) / hits
                        gshare[r["segment"]] = max(gshare.get(r["segment"], 0.0), share)
        trna = {}
        tf = os.path.join(qdir, ename + ".trna.tsv")
        if os.path.exists(tf):
            with open(tf, encoding="utf-8") as fh:
                trna = {r["segment"]: r for r in csv.DictReader(fh, delimiter="\t")}
        tri = {}
        tt = os.path.join(qdir, ename + ".triage.tsv")
        if os.path.exists(tt):
            with open(tt, encoding="utf-8") as fh:
                tri = {r["segment"]: r for r in csv.DictReader(fh, delimiter="\t")}
        archaeon = domain.get(chrom) == "d__Archaea"
        edir = os.path.join(qdir, ename)
        for f in sorted(os.listdir(edir)):
            if not f.endswith(".json"):
                continue
            seg = f[:-5]
            with open(os.path.join(edir, f), encoding="utf-8") as fh:
                summary = json.load(fh)
            x, xf = exp_view(summary)
            if not x or x.get("status") != "ok":
                continue
            s = segs.get(seg, {})
            contig = s.get("contig", "")
            a, b = int(s.get("start") or 0), int(s.get("end") or 0)
            fam = sorted({c[0] for c in ctl if c[1] == contig and overlap(a, b, c[2], c[3]) >= 20})
            base = seg[:-2] if seg.endswith(("_f", "_r")) else seg
            rf = sorted(full.get(base, ()))
            ann = sorted({g[2] for g in rna_genes(root, chrom, contig, annot)
                          if overlap(a, b, g[0], g[1]) >= 20})
            lv = level(x)
            flv = level(xf) if xf else 0
            c = ctx.get(seg, (None, {}))[1]
            cand = max(lv, flv) >= 3 and not fam and not ann and not rf
            nh, h2, term, qc, mc = features(os.path.join(edir, seg), x, xf, chrom)
            gs = gshare.get(seg)
            tr = trna.get(seg, {})
            klass = ""
            if cand:
                regulator = (gs is not None and gs >= GENE_SHARE
                             and int(c.get("top_genera") or 0) >= CTX_GENERA)
                if float(tr.get("share") or 0) >= TRNA_SHARE:
                    klass = "trna"
                elif (qc != "" and mc != "" and mc >= 3 and (qc >= 5 or mc >= 5)
                      and not regulator):
                    klass = "repeat"
                elif nh == 1 and term != "" and term >= 0.5:
                    klass = "terminator"
                else:
                    klass = "structured"
            rows.append(dict(zip(head, [
                qname, seg, rank.get(seg, ""), contig, a, b, s.get("length", ""),
                s.get("igr_type", ""), s.get("genera", ""), x.get("unique", ""),
                x.get("genera", ""), x.get("families", ""), x.get("phyla", ""),
                x.get("avgid", ""), x.get("sig_all", ""), x.get("stacked", ""), lv,
                (xf or {}).get("sig_bp", ""), (xf or {}).get("expected", ""),
                flv if xf else "", ",".join(fam), ",".join(ann), ",".join(rf), c.get("orient", ""),
                c.get("genera", ""), c.get("top_genera", ""), c.get("top_share", ""),
                "" if gs is None else round(gs, 2), c.get("query_locus", ""),
                c.get("query_product", ""), nh, h2, term, qc, mc, int(cand), klass,
                (xf or {}).get("ss", ""), tr.get("share", ""), tr.get("family", ""),
                tr.get("part", "")] + [tri.get(seg, {}).get(k, "") for k in TRIAGE]
                + [flags_of(tri.get(seg, {}), archaeon) if cand else ""])))

    def best(r):
        return max(r["level"], r["fold_level"] or 0)

    def ctx_genera(r):
        return int(r["ctx_top_genera"] or 0)

    rows.sort(key=lambda r: (-r["candidate"], r["class"] != "structured", r["flags"] != "", -best(r),
                             -ctx_genera(r), r["query"], r["segment"]))
    with open(out + ".part", "w", encoding="utf-8") as fh:
        fh.write("\t".join(head) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[h]) for h in head) + "\n")
    os.replace(out + ".part", out)
    n3 = sum(1 for r in rows if best(r) >= 3)
    nc = sum(r["candidate"] for r in rows)
    klasses = [r["class"] for r in rows]
    clear = [r for r in rows if r["class"] == "structured" and not r["flags"]]
    nctx = sum(1 for r in clear if ctx_genera(r) >= CTX_GENERA)
    print(f"{len(rows)} expanded segments in {len(qdirs)} queries: {n3} at L3, {nc} candidates "
          f"(no control, annotated RNA or Rfam overlap): {klasses.count('structured')} structured, "
          f"{klasses.count('repeat')} repeat, {klasses.count('terminator')} terminator, "
          f"{klasses.count('trna')} tRNA-derived; {len(clear)} structured ones without a flag, "
          f"{nctx} of them with a downstream gene family shared across 3 or more genera",
          file=sys.stderr)


if __name__ == "__main__":
    main()
