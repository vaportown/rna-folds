#!/usr/bin/env python3
"""Run CMfinder 0.4 on a gene's leaders and compare its motifs with a frozen prediction.

Usage:
  leader_cmfinder.py run <work dir> <leaders prefix> [--max N] [--min-len L] [--keep ACC]
                    [--taxa T1,T2] [--budget SECONDS]
  leader_cmfinder.py compare <work dir> <prereg dir> <lead>

run: picks one leader per GTDB genus (leaders.py's <prefix>.fa and .tsv; the
genome with the highest-scoring gene hit in each genus, always including --keep),
at most --max (default 120) and at least --min-len nt upstream of the gene
(default 40), only from genomes whose GTDB taxonomy has a rank in --taxa when
given (e.g. o__Caldilineales,o__SSC4: the orders where the lead's motif was
found), writes <work dir>/leaders.fa and runs cmfinder04.pl in <work dir>
with the flags the CMfinder 0.4 README recommends for searching 5' UTRs:
  -skipClustalw -minCandScoreInFinal 10 -combine -fragmentary
  -commaSepEmFlags x--filter-non-frag,--max-degen-per-hit,2,--max-degen-flanking-nucs,7,--degen-keep,--amaa
CMfinder never sees the frozen structure or the pipeline's alignments, only the
leaders, so its motifs are a second prediction made by another method.
--budget stops CMfinder (its whole process group) after that many seconds and
exits 3, leaving cmfinder.log; a finished run writes cmfinder.done.

compare: for each motif CMfinder wrote (leaders.fa.motif.*), maps its base pairs
in the lead's query genome row (the leader of the query genome) to genome
positions and counts how many of the frozen pairs (prereg/<lead>.pairs.tsv,
at their true genome positions: rowpos.py) it has, exactly or shifted by one
position on one side. Writes
<work dir>/compare.tsv.
"""
import csv
import glob
import os
import re
import signal
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prereg  # noqa: E402
import rowpos  # noqa: E402

X86 = os.environ.get("RNA_FOLDS_X86_TOOLS") or os.path.dirname(__import__("shutil").which("cmfinder04.pl") or "")
ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
FLAGS = ["-skipClustalw", "-minCandScoreInFinal", "10", "-combine", "-fragmentary",
         "-commaSepEmFlags",
         "x--filter-non-frag,--max-degen-per-hit,2,--max-degen-flanking-nucs,7,--degen-keep,--amaa"]


def read_fasta(path):
    out, name = {}, None
    for ln in open(path, encoding="ascii"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(ln.strip())
    return {k: "".join(v) for k, v in out.items()}


def genus(tax):
    m = re.search(r"g__([^;]*)", tax or "")
    return m.group(1) if m and m.group(1) else None


def run(work, prefix, opts):
    os.makedirs(work, exist_ok=True)
    seqs = read_fasta(prefix + ".fa")
    by_acc = {n.split("|")[0]: n for n in seqs}
    rows = list(csv.DictReader(open(prefix + ".tsv", encoding="utf-8"), delimiter="\t"))
    rows.sort(key=lambda r: -float(r["bits"]))
    keep = opts["--keep"]
    taxa = {t for t in opts["--taxa"].split(",") if t}
    pick, seen_genus = [], set()
    for r in rows:
        acc = r["accession"]
        if acc not in by_acc or int(r["leader_len"]) < int(opts["--min-len"]):
            continue
        if taxa and acc != keep and not taxa & set(r["taxonomy"].split(";")):
            continue
        g = genus(r["taxonomy"]) or acc
        if acc == keep or g not in seen_genus:
            pick.append((acc, g))
            seen_genus.add(g)
    if keep and keep not in [a for a, _ in pick]:
        raise SystemExit(f"{keep} has no leader in {prefix}")
    # the kept genome first, then the rest in score order, up to --max
    pick.sort(key=lambda x: x[0] != keep)
    pick = pick[: int(opts["--max"])]
    fa = os.path.join(work, "leaders.fa")
    with open(fa, "w", encoding="ascii") as fh:
        for acc, _ in pick:
            fh.write(f">{by_acc[acc]}\n{seqs[by_acc[acc]]}\n")
    print(f"{len(pick)} leaders from {len(seen_genus)} genera", file=sys.stderr)
    env = dict(os.environ, PATH=":".join([d for d in (X86, ENV) if d] + [os.environ.get("PATH", "")]))
    budget = float(opts["--budget"]) if opts["--budget"] else None
    with open(os.path.join(work, "cmfinder.log"), "w", encoding="utf-8") as log:
        p = subprocess.Popen(["perl", os.path.join(X86, "cmfinder04.pl"), *FLAGS, "leaders.fa"],
                             cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT,
                             start_new_session=True)
        try:
            rc = p.wait(timeout=budget)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGTERM)
            try:
                p.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
                p.wait()
            print(f"CMfinder stopped after {budget:.0f} s", file=sys.stderr)
            raise SystemExit(3)
    if rc != 0:
        raise SystemExit(f"cmfinder04.pl exit {rc}; see {work}/cmfinder.log")
    open(os.path.join(work, "cmfinder.done"), "w").close()


def motif_rows(path):
    """Rows of a CMfinder motif: name -> (aligned row, start, end) in the input
    sequence, from '#=GS name DE start..end' or a name/start-end suffix."""
    order, seqs, gc = prereg.read_sto(path)
    de = {}
    for ln in open(path, encoding="ascii", errors="replace"):
        m = re.match(r"#=GS\s+(\S+)\s+DE\s+(\d+)\.\.(\d+)", ln)
        if m:
            de[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    out = {}
    for n in order:
        if n in de:
            s, e = de[n]
            base = n
        else:
            m = re.match(r"(.*)/(\d+)-(\d+)$", n)
            if not m:
                continue
            base, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        out[n] = (base, seqs[n], s, e)
    return out, gc


def to_genome(base, k):
    """Genome position of position k (1-based) of a leader named acc|contig|a-b|strand."""
    a, b = (int(x) for x in base.split("|")[2].split("-"))
    return a + k - 1 if base.split("|")[3] == "+" else b - k + 1


def compare(work, pdir, lead):
    leads = {r["lead"]: r for r in csv.DictReader(open(os.path.join(pdir, "leads.tsv")), delimiter="\t")}
    acc = leads[lead]["query_row"].split("|")[0]
    # pairs.tsv labels can be one too low after a residue the frozen row lacks
    # (rowpos.py); compare at the true genome positions
    true = rowpos.relabel(pdir, lead)
    frozen = set()
    helix = {}
    sig = set()
    for r in csv.DictReader(open(os.path.join(pdir, lead + ".pairs.tsv")), delimiter="\t"):
        if r["pos_i"] and r["pos_j"]:
            p = frozenset((true[int(r["pos_i"])], true[int(r["pos_j"])]))
            frozen.add(p)
            helix[p] = r["helix"]
            if r["evalue"]:
                sig.add(p)
    out = []
    for path in sorted(glob.glob(os.path.join(work, "leaders.fa.motif.*"))):
        if path.endswith((".cm", ".log", ".txt", ".pdf", ".svg")):
            continue
        rows, gc = motif_rows(path)
        q = [(n, v) for n, v in rows.items() if v[0].split("|")[0] == acc]
        ss = gc.get("SS_cons", "")
        pairs = prereg.pairs_of(ss) if ss else []
        rec = {"motif": os.path.basename(path), "nseq": len(rows), "alen": len(ss),
               "bp": len(pairs), "query_in": int(bool(q)), "query_span": "",
               "frozen_exact": "", "frozen_near": "", "sig_exact": "", "helices": ""}
        if q:
            n, (base, row, s, e) = q[0]
            colpos, k = {}, 0
            for col, c in enumerate(row, 1):
                if c.isalpha():
                    colpos[col] = to_genome(base, s + k)
                    k += 1
            mp = [frozenset((colpos[i], colpos[j])) for i, j in pairs if i in colpos and j in colpos]
            exact = [p for p in mp if p in frozen]
            near = []
            for p in mp:
                if p in frozen:
                    continue
                a, b = sorted(p)
                if any(frozenset((a + da, b + db)) in frozen
                       for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1))):
                    near.append(p)
            rec.update(query_span=f"{to_genome(base, s)}-{to_genome(base, e)}",
                       frozen_exact=f"{len(exact)}/{len(frozen)}", frozen_near=len(near),
                       sig_exact=f"{sum(1 for p in exact if p in sig)}/{len(sig)}",
                       helices=",".join(sorted({helix[p] for p in exact}, key=int)))
        out.append(rec)
    with open(os.path.join(work, "compare.tsv"), "w", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]) if out else ["motif"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print("\t".join(str(v) for v in r.values()))


def main():
    argv = sys.argv[1:]
    if argv[:1] == ["compare"] and len(argv) == 4:
        compare(*argv[1:])
        return
    if argv[:1] != ["run"] or len(argv) < 3:
        raise SystemExit(__doc__)
    opts = {"--max": 120, "--min-len": 40, "--keep": "", "--taxa": "", "--budget": ""}
    pos, i = [], 1
    while i < len(argv):
        if argv[i] in opts:
            opts[argv[i]] = argv[i + 1]
            i += 2
        else:
            pos.append(argv[i])
            i += 1
    run(pos[0], pos[1], opts)


if __name__ == "__main__":
    main()
