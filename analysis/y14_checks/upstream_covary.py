#!/usr/bin/env python3
"""Does the hairpin upstream of y14 covary? A sequence-only test.

Usage: upstream_covary.py <upstream.fa> <out dir> [--len 45] [ref=name:anchor ...]

<upstream.fa> is upstream_hairpin.py --anchor's output: for each hit, the leader
sequence ending just before the hit's base in the model's first paired column
(helix 1's outermost pair). The last --len nt of each (those with at least
--len - 5) are kept, identical ones once, and aligned by MAFFT L-INS-i
(mafft, on PATH or in $RNA_FOLDS_BIN), which sees no structure. R-scape 2.0.4.a then folds
the alignment from its covariation (--cacofold, no structure given), and its
significant pairs (E < 0.05) are printed with, for each ref row, the genome
positions of the two bases: ref=<hit name>:<genome position of that hit's
anchor base>, on the + strand.

Writes <out>/up.fa, up.afa, up.sto and R-scape's files in <out>/rscape.
"""
import os
import re
import subprocess
import sys

RSCAPE = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "R-scape")
MAFFT = os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "mafft")


def read_fa(path):
    recs, name = {}, None
    for ln in open(path, encoding="ascii"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            recs[name] = []
        elif name:
            recs[name].append(ln.strip())
    return {k: "".join(v).upper().replace("T", "U") for k, v in recs.items()}


def main():
    args = sys.argv[1:]
    length = 45
    if "--len" in args:
        i = args.index("--len")
        length = int(args[i + 1])
        del args[i:i + 2]
    refs = {}
    for a in [x for x in args if x.startswith("ref=")]:
        name, pos = a[4:].rsplit(":", 1)
        refs[name] = int(pos)
        args.remove(a)
    fa_in, out = args
    os.makedirs(out, exist_ok=True)
    recs = read_fa(fa_in)
    keep, seen = {}, {}
    for n, s in recs.items():
        w = s[-length:]
        if len(w) < length - 5:
            continue
        if w in seen and n not in refs:
            continue
        seen.setdefault(w, n)
        keep[n] = w
    print(f"{len(recs)} windows; {len(keep)} kept ({length} nt before helix 1, identical ones once, "
          f"refs always)")
    up = os.path.join(out, "up.fa")
    with open(up, "w", encoding="ascii") as fh:
        for k, (n, s) in enumerate(keep.items()):
            fh.write(f">s{k}\n{s}\n")
    names = list(keep)
    afa = os.path.join(out, "up.afa")
    with open(afa, "w", encoding="ascii") as fh:
        subprocess.run([MAFFT, "--localpair", "--maxiterate", "1000", "--quiet", "--thread", "3", up], stdout=fh,
                       check=True, timeout=1500)
    rows, cur = {}, None
    for ln in open(afa, encoding="ascii"):
        if ln.startswith(">"):
            cur = names[int(ln[2:].split()[0])]
            rows[cur] = ""
        else:
            rows[cur] += ln.strip().upper().replace("T", "U")
    width = len(next(iter(rows.values())))
    sto = os.path.join(out, "up.sto")
    lab = {n: f"s{k}" for k, n in enumerate(names)}
    with open(sto, "w", encoding="ascii") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for n in names:
            fh.write(f"{lab[n]:<8}{rows[n]}\n")
        fh.write("//\n")
    rdir = os.path.abspath(os.path.join(out, "rscape"))
    os.makedirs(rdir, exist_ok=True)
    p = subprocess.run([RSCAPE, "--cacofold", "--outdir", rdir, "--outname", "up", os.path.abspath(sto)],
                       cwd=rdir, capture_output=True, text=True, timeout=1800)
    open(os.path.join(rdir, "up.out"), "w", encoding="ascii").write(p.stdout + p.stderr)
    head = re.search(r"# MSA \S+ nseq (\d+) \(\d+\) alen (\d+).*?avgid ([0-9.]+)", p.stdout)
    print(f"alignment: {width} columns; R-scape: " + (f"nseq {head.group(1)}, alen {head.group(2)}, avgid "
                                                    f"{head.group(3)}" if head else "header not found"))

    def where(n, col):
        """Genome position of row n's residue in alignment column col (1-based), or None."""
        if n not in refs:
            return None
        r = rows[n]
        if not r[col - 1].isalpha():
            return None
        after = sum(1 for c in r[col:] if c.isalpha())
        return refs[n] - 1 - after

    sig = []
    for ln in p.stdout.splitlines():
        f = ln.split()
        if len(f) >= 8 and f[0] in ("*", "~") and f[1].isdigit() and f[2].isdigit():
            sig.append((int(f[1]), int(f[2]), f[0], f[3], f[4], f[5] if len(f) > 5 else ""))
    print(f"pairs R-scape reports in its covariation table ('*' significant in the CaCoFold structure, "
          f"'~' significant outside it): {len(sig)}")
    for i, j, mark, score, ev, subs in sig:
        cells = []
        for n in refs:
            a, b = where(n, i), where(n, j)
            ri = rows[n][i - 1] if rows[n][i - 1].isalpha() else "-"
            rj = rows[n][j - 1] if rows[n][j - 1].isalpha() else "-"
            cells.append(f"{n.split('|')[1]} {a}-{b} {ri}{rj}")
        print(f"   {mark} {i:>3}-{j:<3} score {score} E {ev}  | " + " | ".join(cells))
    for ln in p.stdout.splitlines():
        if ln.startswith("# BPAIRS") or ln.startswith("# avg substitutions"):
            print("   " + ln)
    cs = os.path.join(rdir, "up.cacofold.sto")
    if os.path.exists(cs):
        ss = "".join(ln.split()[2] for ln in open(cs, encoding="ascii") if ln.startswith("#=GC SS_cons"))
        print(f"CaCoFold structure:\n   {ss}")
        for n in refs:
            print(f"   {rows[n]}  {n.split('|')[1]}")


if __name__ == "__main__":
    main()
