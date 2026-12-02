#!/usr/bin/env python3
"""RNAcode on a lead's held-out alignment, whole and cut to a window of the query.

Usage: lead_rnacode.py <repo> <lead> <aligned.sto> <out dir> [lo-hi ...]

Rows as triage.py picks them (the query and up to 15 others spread over
identity 0.5-0.97 that cover 70% of the query; columns where the query has a
gap left out). Each lo-hi is a window in true genome positions of the query
(rowpos.py); "all" is the whole row. Prints every segment RNAcode reports
(tabular), with the window's genome coordinates of the segment, so a coding
signal can be placed: inside the motif or in the gene the leader runs into.
"""
import os
import subprocess
import sys

repo, lead, sto, out = sys.argv[1:5]
wins = sys.argv[5:] or ["all"]
sys.path.insert(0, os.path.join(repo, "pipeline"))
import prereg  # noqa: E402
import rowpos  # noqa: E402
import triage  # noqa: E402

os.makedirs(out, exist_ok=True)
labels, true = rowpos.positions(os.path.join(repo, "prereg"), lead, os.path.join(repo, "data", "genomes"))
names, aseq, gc = prereg.read_sto(sto)
q = "QUERY"
qcols = [i for i, c in enumerate(aseq[q]) if c not in "-."]
pos_of_col = {c: true[k] for k, c in enumerate(qcols)}
for w in wins:
    if w == "all":
        keep = qcols
    else:
        lo, hi = (int(x) for x in w.split("-"))
        keep = [c for c in qcols if lo <= pos_of_col[c] <= hi]
    sub = {n: "".join(aseq[n][i] for i in keep) for n in names}
    # reuse triage's row choice by handing it the cut alignment
    rows = {n: triage.clean(sub[n]) for n in names}
    cand = []
    for n in names:
        if n == q:
            continue
        cov = sum(c != "-" for c in rows[n]) / len(rows[q])
        idv = triage.identity(rows[q], rows[n])
        if cov >= 0.7 and 0.5 <= idv <= 0.97:
            cand.append((idv, n))
    cand.sort()
    k = min(15, len(cand))
    pick = list(dict.fromkeys(cand[round(x * (len(cand) - 1) / max(k - 1, 1))][1] for x in range(k))) if cand else []
    tag = w.replace("-", "_")
    aln = os.path.join(out, f"{tag}.aln")
    nm = [q] + pick
    with open(aln, "w", encoding="ascii") as fh:
        fh.write("CLUSTAL W(1.83) multiple sequence alignment\n\n")
        for s in range(0, len(keep), 60):
            for x, n in enumerate(nm):
                fh.write(f"s{x:02d}        {rows[n][s:s + 60]}\n")
            fh.write("\n")
    p = subprocess.run([triage.RNACODE, "--tabular", aln], capture_output=True, text=True, timeout=900)
    open(os.path.join(out, f"{tag}.rnacode.txt"), "w").write(p.stdout)
    qpos = [pos_of_col[c] for c in keep]
    print(f"== window {w}: {len(keep)} columns, {len(nm)} rows (identity to query "
          f"{min(i for i, _ in cand):.2f}-{max(i for i, _ in cand):.2f} of {len(cand)} eligible)" if cand else
          f"== window {w}: no eligible rows")
    segs = []
    for line in p.stdout.splitlines():
        f = line.split()
        if len(f) >= 11 and f[6] == "s00":
            a, b = int(f[7]), int(f[8])  # 1-based positions in the ungapped query row
            segs.append((float(f[10]), f[1] + f[2], a, b, float(f[9])))
    if not segs:
        print("   no segment")
    for pv, fr, a, b, sc in sorted(segs)[:6]:
        ga, gb = qpos[min(a, len(qpos)) - 1], qpos[min(b, len(qpos)) - 1]
        print(f"   p {pv:.3g}  frame {fr}  score {sc:.1f}  query residues {a}-{b} = genome {ga}-{gb}")
