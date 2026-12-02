#!/usr/bin/env python3
"""tRNA-derived segments: do an expansion's homologs sit on tRNA or tmRNA genes?

Usage: trna_check.py <query dir> <NAME> <IGR db> <Rfam.cm> [--cpu 2] [--budget SECONDS]
                     [segment ids...]

Integrative elements insert at the 3' end of a tRNA or tmRNA gene and carry a
copy of that end at their far side (the attachment site), and tRNA-derived
repeats keep the tRNA's T-arm. Such pieces covary like a structured RNA, lie
in no annotated RNA gene of the query, and are too short for Rfam's models to
score: in Coraliomargarita, segment q00693 (62 nt, next to an integrase gene)
holds a T-arm, the 3' strand of the acceptor stem and CCA, and the tRNA model
scored the T-arm alone at 9.3 bits. Its homologs, though, are mostly the 3'
ends of complete tRNA genes (138 of 145).

For each expanded segment at L3 (evaluate.py's rule, in the all-pairs test or
in the CaCoFold structure), or each segment named, the IGR records holding its
last round's hits are fetched from <IGR db> (esl-sfetch index; records named
<accession>|<contig>|<A>-<B>, hits <record>/<from>-<to>) and searched with
Rfam's tRNA, tRNA-Sec and tmRNA models (cmfetch from <Rfam.cm>; cmsearch
--cut_ga --notrunc). A hit is on a gene when a gene hit overlaps it by 15 nt or
more.

- --notrunc: by default cmsearch also looks for hits cut off by a record's
  ends, within the model's window W of either end (546 nt for tmRNA). In one
  batch of 536 records, 509 were no longer than 2W, so that slow search covered
  almost every residue: the tmRNA model alone ran for over 19 minutes on one
  thread and was stopped, against 6.6 minutes with --notrunc. The tRNA model
  found the same 53 hits either way.
- --nohmm for the tRNA model: its consensus is a tRNA with a short variable
  loop, and its HMM filter stages drop tRNAs with a long variable arm. In
  Caldilinea, segment q02250 holds a tRNA-Leu-like gene (anticodon GAG, a 14-nt
  variable region) that the tRNA model scores at 45.4 bits (GA 29) with --nohmm
  or --max, and misses with the default filters (even at E <= 100) or with
  --mid. Of the segment's 381 homologs, the filtered search put 350 on a tRNA
  gene and the unfiltered one 379, so its class was right either way; the
  setting matters for a segment whose homologs are mostly such tRNAs. On the
  536 records the tRNA model took 39 s of CPU without its HMM stages and 1.8 s
  with them, and found 54 hits instead of 53; the tmRNA model, which keeps its
  filters, took 6.6 minutes. The tRNA-Sec model, whose consensus has the long
  variable arm, keeps them too: without them it alone had not finished those
  records after 114 s.

Writes <query dir>/<NAME>.trna.tsv: segment, homologs, on_gene, share, the
family most of them sit on, the part of that gene they cover (3' when they
start 25 nt or more into it, 5' when they end before its last 25 nt, else
whole; majority), and search, the search settings (SEARCH). Rows already in the
table are kept when their search is the current one, so a run after a new wave
checks only the new segments, and rows made with older settings are checked
again. Segments are searched in batches of about BATCH records and the table is
written after each; with --budget, no batch starts unless one as long as the
longest so far would end within that many seconds. The exit status is 3 while
segments are left, or when another check of the same query and NAME holds its
lock (<NAME>.trna.lock), and 0 when all are checked.
"""
import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import exp_view, level  # noqa: E402

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
# the permuted tmRNAs of alpha- and betaproteobacteria and cyanobacteria are left
# out: none of the yield or recall lineages has them, and each of their models
# is as long as tmRNA's, the slowest of the search
FAMILIES = ("tRNA", "tRNA-Sec", "tmRNA")
NOHMM = ("tRNA",)  # searched without the HMM filter stages
SEARCH = "nohmm1"  # the settings' name in the table; rows made otherwise are redone
MIN_OVERLAP = 15
END = 25
HEAD = ["segment", "homologs", "on_gene", "share", "family", "part", "search"]
BATCH = 600  # IGR records per cmsearch run


def hits_of(qdir, name, seg):
    """(record, start, end) of the last finished round's hits, in record coordinates."""
    with open(os.path.join(qdir, name, seg + ".json"), encoding="utf-8") as fh:
        summary = json.load(fh)
    x, xf = exp_view(summary)
    if not x or x.get("status") != "ok":
        return None, 0
    best = max(level(x), level(xf) if xf else 0)
    fa = os.path.join(qdir, name, seg, "r%d.fa" % x["round"])
    out = []
    if os.path.exists(fa):
        with open(fa, encoding="ascii") as fh:
            for line in fh:
                if line.startswith(">"):
                    rec, _, span = line[1:].split()[0].rpartition("/")
                    f, t = (int(v) for v in span.split("-"))
                    out.append((rec, min(f, t), max(f, t)))
    return out, best


def search(todo, db, rfam, cpu, tmp):
    """record -> [(start, end, strand, family)] of the tRNA/tmRNA genes in the
    IGR records that hold these segments' hits."""
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    try:
        recs = sorted({h[0] for hits in todo.values() for h in hits})
        with open(os.path.join(tmp, "records.txt"), "w", encoding="ascii") as fh:
            fh.write("\n".join(recs) + "\n")
        fa = os.path.join(tmp, "records.fa")
        with open(fa, "w", encoding="ascii") as fh:
            subprocess.run([os.path.join(ENV, "esl-sfetch"), "-f", db,
                            os.path.join(tmp, "records.txt")], stdout=fh, check=True)
        genes = defaultdict(list)
        runs = ((NOHMM, ["--nohmm"]), (tuple(f for f in FAMILIES if f not in NOHMM), []))
        for i, (fams, filters) in enumerate(runs):
            if not fams:
                continue
            cm = os.path.join(tmp, "genes%d.cm" % i)
            with open(os.path.join(tmp, "families%d.txt" % i), "w", encoding="ascii") as fh:
                fh.write("\n".join(fams) + "\n")
            with open(cm, "w", encoding="ascii") as fh:
                subprocess.run([os.path.join(ENV, "cmfetch"), "-f", rfam,
                                os.path.join(tmp, "families%d.txt" % i)], stdout=fh, check=True)
            tbl = os.path.join(tmp, "genes%d.tbl" % i)
            subprocess.run([os.path.join(ENV, "cmsearch"), "--cut_ga", "--notrunc", *filters,
                            "--cpu", cpu, "--tblout", tbl, "-o", os.devnull, cm, fa], check=True)
            with open(tbl, encoding="ascii") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.split()
                    a, b = sorted((int(f[7]), int(f[8])))
                    genes[f[0]].append((a, b, f[9], f[2]))
        return genes
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def row(seg, hits, genes):
    on, fam, part = 0, Counter(), Counter()
    for rec, hs, he in hits:
        best = None
        for a, b, st, family in genes.get(rec, ()):
            o = min(he, b) - max(hs, a) + 1
            if o >= MIN_OVERLAP and (best is None or o > best[0]):
                best = (o, a, b, st, family)
        if best is None:
            continue
        on += 1
        _, a, b, st, family = best
        fam[family] += 1
        # start and end of the hit along the gene, from its 5' end
        rs, re_ = (hs - a, he - a) if st == "+" else (b - he, b - hs)
        glen = b - a + 1
        part["3'" if rs >= END else ("5'" if re_ < glen - END else "whole")] += 1
    return [seg, str(len(hits)), str(on), str(round(on / len(hits), 2)),
            fam.most_common(1)[0][0] if fam else "",
            part.most_common(1)[0][0] if part else "", SEARCH]


def write(out, done):
    with open(out + ".part", "w", encoding="utf-8") as fh:
        fh.write("\t".join(HEAD) + "\n")
        for seg in sorted(done):
            fh.write("\t".join(done[seg]) + "\n")
    os.replace(out + ".part", out)


def main():
    argv = sys.argv[1:]
    cpu, budget, pos = "2", 0.0, []
    while argv:
        x = argv.pop(0)
        if x == "--cpu":
            cpu = argv.pop(0)
        elif x == "--budget":
            budget = float(argv.pop(0))
        else:
            pos.append(x)
    t0 = time.time()
    qdir, name, db, rfam = pos[:4]
    out = os.path.join(qdir, name + ".trna.tsv")
    # one check per query and expansion at a time: a second one would share the
    # tmp dir; the kernel drops the lock when its holder exits, however it exits
    lock = open(os.path.join(qdir, name + ".trna.lock"), "w", encoding="ascii")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f"{qdir}: another tRNA check of {name} is running", file=sys.stderr)
        sys.exit(3)
    done = {}
    if os.path.exists(out):
        with open(out, encoding="utf-8") as fh:
            next(fh, None)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                # rows made with other search settings are checked again
                if f and f[0] and len(f) == len(HEAD) and f[-1] == SEARCH:
                    done[f[0]] = f
    edir = os.path.join(qdir, name)
    named = pos[4:]
    segs = named or sorted(f[:-5] for f in os.listdir(edir) if f.endswith(".json"))
    todo = {}
    for seg in segs:
        if seg in done:
            continue
        hits, best = hits_of(qdir, name, seg)
        if hits and (named or best >= 3):
            todo[seg] = hits
    # batches of up to BATCH records, the table written after each, so a run
    # cut off by the caller's deadline keeps what it finished
    batches, cur, size = [], {}, 0
    for seg in sorted(todo):
        n = len({h[0] for h in todo[seg]})
        if cur and size + n > BATCH:
            batches.append(cur)
            cur, size = {}, 0
        cur[seg] = todo[seg]
        size += n
    if cur:
        batches.append(cur)
    checked, longest = 0, 0.0
    for batch in batches:
        # the first batch always runs (the caller checks its own deadline first);
        # a later one only when a batch as long as the longest so far still fits
        if budget and checked and time.time() - t0 + longest > budget:
            break
        t1 = time.time()
        genes = search(batch, db, rfam, cpu, os.path.join(qdir, name + ".trna.tmp"))
        for seg, hits in batch.items():
            done[seg] = row(seg, hits, genes)
        checked += len(batch)
        write(out, done)
        longest = max(longest, time.time() - t1)
    if not os.path.exists(out):
        write(out, done)
    high = sum(1 for r in done.values() if float(r[3] or 0) >= 0.5)
    left = len(todo) - checked
    print(f"{qdir}: {checked} segments checked, {len(done)} in the table, {high} with half "
          f"or more of their homologs on a tRNA or tmRNA gene"
          + (f"; budget reached with {left} left" if left else ""), file=sys.stderr)
    sys.exit(3 if left else 0)


if __name__ == "__main__":
    main()
