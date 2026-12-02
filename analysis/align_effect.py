#!/usr/bin/env python3
"""Same held-out sequences, two alignments: does the structure model make the covariation?

Usage: align_effect.py <repo> <lead> <hits.fa> <structure cm> <out dir> [--prereg DIR]

DIR holds the lead's frozen files (leads.tsv, <lead>.cacofold.sto, .pairs.tsv,
.seen.txt); the default is <repo>/prereg, and the archaeal lead's are in
<repo>/prereg/archaea.

<hits.fa> holds a search's hits (refine.py's r<N>.fa: names target/from-to,
target = acc|contig|from-to|strand), or prereg_test.py's hits.fa, whose first
record, QUERY, is the frozen query row and is skipped (it is not a hit; until
2026-12-01 it was counted as a hit identical to a frozen row, which made the
first output line's counts one too high). Hits from genomes the frozen prediction saw
(prereg/<lead>.seen.txt), and hits identical to a frozen row, are dropped, as in
prereg_test.py. The rest, with the frozen query row (to map columns), are
aligned twice:
  seqonly: to a model of the frozen alignment built without its structure
           (cmbuild --noss), as prereg_test.py does;
  struct:  to <structure cm> (the search's own model, built with a structure).
  mafft:   MAFFT L-INS-i (mafft, on PATH or in $RNA_FOLDS_BIN), another sequence-only
           method; its columns are those where the query row has a residue.
In each, the frozen pairs are mapped through the query row, the query row is
dropped, and R-scape 2.0.4.a tests them as the given structure (--lancaster -s,
with drawings and its power table). Prints, pair by pair, substitutions, power
and E-value in each alignment.
"""
import os
import re
import subprocess
import sys

argv = sys.argv[1:]
pdir_opt = None
if "--prereg" in argv:
    i = argv.index("--prereg")
    pdir_opt = argv[i + 1]
    del argv[i:i + 2]
repo, lead, hits_fa, struct_cm, out = argv[:5]
sys.path.insert(0, os.path.join(repo, "pipeline"))
import expand  # noqa: E402
import prereg  # noqa: E402
from prereg_test import wuss  # noqa: E402

RSCAPE = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "R-scape")
pdir = pdir_opt or os.path.join(repo, "prereg")
os.makedirs(out, exist_ok=True)
import csv  # noqa: E402

leads = {r["lead"]: r for r in csv.DictReader(open(os.path.join(pdir, "leads.tsv")), delimiter="\t")}
qrow = leads[lead]["query_row"]
seen = {ln.strip() for ln in open(os.path.join(pdir, lead + ".seen.txt")) if ln.strip()}
frozen_sto = os.path.join(pdir, lead + ".cacofold.sto")
order, seqs, _ = prereg.read_sto(frozen_sto)
fro = ["".join(c for c in seqs[n] if c.isalpha()).upper().replace("U", "T") for n in order]
row = seqs[qrow]
span, sub = qrow.split("|")[2].split("/")
igr0 = int(span.split("-")[0])
f0, t0 = (int(x) for x in sub.split("-"))
step = 1 if t0 >= f0 else -1
qseq = "".join(c for c in row if c.isalpha()).upper().replace("U", "T")
qpos = [igr0 - 1 + f0 + k * step for k in range(len(qseq))]
frozen = []
for r in csv.DictReader(open(os.path.join(pdir, lead + ".pairs.tsv")), delimiter="\t"):
    if r["pos_i"] and r["pos_j"]:
        frozen.append((int(r["helix"]), int(r["pos_i"]), int(r["pos_j"])))

# held-out hits
recs, name = {}, None
for ln in open(hits_fa, encoding="ascii"):
    if ln.startswith(">"):
        name = ln[1:].split()[0]
        recs[name] = []
    elif name:
        recs[name].append(ln.strip())
recs.pop("QUERY", None)   # prereg_test.py's hits.fa starts with the frozen query row
held, dropped_seen, dropped_same = {}, 0, 0
for n, parts in recs.items():
    s = "".join(parts).upper().replace("U", "T")
    if n.split("|")[0] in seen:
        dropped_seen += 1
    elif any(s in f or (f in s and len(f) >= 0.9 * len(s)) for f in fro):
        dropped_same += 1
    else:
        held[n] = s
fa = os.path.join(out, "held.fa")
with open(fa, "w", encoding="ascii") as fh:
    fh.write(f">QUERY\n{qseq}\n")
    for n, s in held.items():
        fh.write(f">{n.replace('/', '_')}\n{s}\n")
print(f"{len(recs)} hits; {dropped_seen} from seen genomes and {dropped_same} identical to a frozen row dropped; "
      f"{len(held)} held out")

noss = os.path.join(out, "frozen.noss.cm")
if not os.path.exists(noss):
    expand.run([expand.CMBUILD, "-F", "--noss", noss, frozen_sto])


def aligned(cm, tag):
    if tag == "mafft":
        afa = os.path.join(out, "mafft.afa")
        with open(afa, "w", encoding="ascii") as fh:
            subprocess.run([os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mafft"), "--localpair", "--maxiterate", "1000", "--quiet",
                            "--thread", "2", fa], stdout=fh, check=True, timeout=3600)
        names, aseq, cur = [], {}, None
        for ln in open(afa, encoding="ascii"):
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                names.append(cur)
                aseq[cur] = ""
            else:
                aseq[cur] += ln.strip().upper()
        match = [k for k, c in enumerate(aseq["QUERY"]) if c.isalpha()]
        return names, aseq, match
    sto = os.path.join(out, f"{tag}.aligned.sto")
    expand.run([expand.CMALIGN, "--cpu", "2", "-o", sto, cm, fa])
    names, aseq, gc = prereg.read_sto(sto)
    return names, aseq, [k for k, c in enumerate(gc["RF"]) if c not in ".~"]


def test(cm, tag):
    names, aseq, match = aligned(cm, tag)
    col_of, k = {}, 0
    for cidx, c in enumerate(aseq["QUERY"]):
        if c.isalpha():
            col_of[qpos[k]] = cidx
            k += 1
    mpos = {cidx: m + 1 for m, cidx in enumerate(match)}
    mapped = {}
    for h, pi, pj in frozen:
        ci, cj = col_of.get(pi), col_of.get(pj)
        if ci in mpos and cj in mpos:
            a, b = sorted((mpos[ci], mpos[cj]))
            mapped[(a, b)] = (h, pi, pj)
    tst = os.path.join(out, f"{tag}.test.sto")
    width = max(len(n) for n in names) + 2
    with open(tst, "w", encoding="ascii") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for n in names:
            if n != "QUERY":
                fh.write(n.ljust(width) + "".join(aseq[n][c] for c in match).upper().replace(".", "-") + "\n")
        fh.write("#=GC SS_cons".ljust(width) + wuss(list(mapped), len(match)) + "\n//\n")
    odir = os.path.abspath(os.path.join(out, f"{tag}.rscape"))
    os.makedirs(odir, exist_ok=True)
    p = subprocess.run([RSCAPE, "--lancaster", "-s", "--outdir", odir, "--outname", tag, os.path.abspath(tst)],
                       cwd=odir, capture_output=True, text=True, timeout=1800)
    open(os.path.join(odir, tag + ".out"), "w").write(p.stdout)
    sig, power = {}, {}
    for ln in p.stdout.splitlines():
        f = ln.split()
        if len(f) >= 8 and f[0] in ("*", "~") and f[1].isdigit():
            sig[tuple(sorted((int(f[1]), int(f[2]))))] = float(f[4])
    in_power = False
    for ln in p.stdout.splitlines():
        if ln.startswith("# Power analysis of given structure"):
            in_power = True
            continue
        if in_power:
            m = re.match(r"#?\s*(\*?)\s*(\d+)\s+(\d+)\s+(\d+)\s+([0-9.]+)\s*$", ln)
            if m:
                power[tuple(sorted((int(m.group(2)), int(m.group(3)))))] = (int(m.group(4)), float(m.group(5)))
    head = re.search(r"# MSA \S+ nseq (\d+).*?avgid ([0-9.]+)", p.stdout)
    exp_m = re.search(r"# BPAIRS expected to covary ([0-9.]+)", p.stdout)
    return mapped, sig, power, (head.group(1), head.group(2)) if head else ("?", "?"), (exp_m.group(1) if exp_m else "?")


TAGS = (("seqonly", noss), ("struct", struct_cm), ("mafft", None))
res = {tag: test(cm, tag) for tag, cm in TAGS}
print(f"{'helix':>5} {'query pair':>19} |{'seq-only: subs power E':>26} | {'structure: subs power E':>26} | "
      f"{'MAFFT: subs power E':>26}")
by_genome = {}
for tag, (mapped, sig, power, head, exp_) in res.items():
    for (a, b), (h, pi, pj) in mapped.items():
        by_genome.setdefault((h, pi, pj), {})[tag] = ((a, b), power.get((a, b)), sig.get((a, b)))
for (h, pi, pj) in sorted(by_genome, key=lambda x: (x[0], x[1])):
    cells = []
    for tag, _ in TAGS:
        v = by_genome[(h, pi, pj)].get(tag)
        if not v:
            cells.append("not mapped".rjust(26))
            continue
        (a, b), pw, e = v
        sp = f"{pw[0]:>4} {pw[1]:.2f}" if pw else "   -    -"
        cells.append(f"{a:>3}-{b:<3} {sp} {('%.1e' % e) if e is not None else '':>8}")
    print(f"{h:>5} {pi:>9}-{pj:<9} | " + " | ".join(cells))
for tag, (mapped, sig, power, head, exp_) in res.items():
    n_sig = sum(1 for k in mapped if k in sig)
    exp_sum = sum(power[k][1] for k in mapped if k in power)
    print(f"{tag}: nseq {head[0]}, avgid {head[1]}, frozen pairs mapped {len(mapped)}, significant {n_sig}, "
          f"expected from power {exp_sum:.1f} (R-scape: {exp_})")
