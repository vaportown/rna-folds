#!/usr/bin/env python3
"""Freeze a published motif alignment as a control lead, in prereg.py's format.

Usage: prereg_external.py <out dir> <tag> <alignment.sto> <row> <query name> <seen.txt>
                          [--fold] [--work DIR]

<row> is the alignment row whose genome positions anchor the frozen pairs;
<query name> renames it in prereg.py's form, acc|contig|from-to/f-t (t < f
when the row is on the minus strand), so that prereg_test.py and
leader_cmfinder.py map any later alignment's columns to the same genome
positions. The row's sequence must be that stretch of the genome.

The structure is the alignment's SS_cons as published, or with --fold the
structure R-scape's CaCoFold folds from the published sequences (significant
pairs as constraints), as prereg.py freezes the pipeline's own leads. R-scape
2.0.4.a runs on the published sequences either way, for the pairs' E-values
and the number of pairs expected to covary.

<seen.txt> lists the genomes the published sequences came from, so that
prereg_test.py holds out every other genome.

Writes <out dir>/<tag>.cacofold.sto (the published rows, the query row
renamed, and the frozen structure), <tag>.pairs.tsv, <tag>.seen.txt, and the
line for <tag> in <out dir>/leads.tsv (replacing an earlier one). R-scape's
output stays in --work (default data/work/controls/<tag>).
"""
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prereg  # noqa: E402
import rscape_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def write_sto(path, order, seqs, ss_lines, rename):
    width = max(len(rename.get(n, n)) for n in order) + 2
    with open(path, "w", encoding="ascii") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for n in order:
            fh.write(rename.get(n, n).ljust(width) + seqs[n] + "\n")
        for tag, ss in ss_lines:
            fh.write(("#=GC " + tag).ljust(width) + ss + "\n")
        fh.write("//\n")


def main():
    argv = sys.argv[1:]
    fold = "--fold" in argv
    argv = [a for a in argv if a != "--fold"]
    work = None
    if "--work" in argv:
        k = argv.index("--work")
        work = argv[k + 1]
        del argv[k:k + 2]
    if len(argv) != 6:
        raise SystemExit(__doc__)
    out, tag, sto, row, qname, seenf = argv
    work = work or os.path.join(HERE, "..", "data", "work", "controls", tag)
    os.makedirs(out, exist_ok=True)
    os.makedirs(work, exist_ok=True)

    order, seqs, gc = prereg.read_sto(sto)
    if row not in seqs:
        raise SystemExit(f"{row} is not a row of {sto}")
    parts = qname.split("|")
    span, sub = parts[2].split("/")
    igr0 = int(span.split("-")[0])
    f, t = (int(x) for x in sub.split("-"))
    step = 1 if t >= f else -1
    nres = sum(1 for c in seqs[row] if c.isalpha())
    if nres != abs(t - f) + 1:
        raise SystemExit(f"{row} has {nres} residues; {qname} names {abs(t - f) + 1}")

    base = os.path.join(work, tag + ".published.sto")
    write_sto(base, order, seqs, [("SS_cons", gc["SS_cons"])], {row: qname})
    if fold:
        r = rscape_run.run_one(base, work, "fold", rscape_run.RSCAPE)
        frozen = os.path.join(work, tag + ".published.cacofold.sto")
        if r.get("status") != "ok" or not os.path.exists(frozen):
            raise SystemExit(f"CaCoFold failed on {base}: {r.get('status')}")
        order2, seqs2, gc2 = prereg.read_sto(frozen)
        ss_lines = [(k, v) for k, v in gc2.items() if k.startswith("SS_cons")]
    else:
        r = rscape_run.run_one(base, work, "given", rscape_run.RSCAPE)
        if r.get("status") != "ok":
            raise SystemExit(f"R-scape failed on {base}: {r.get('status')}")
        frozen = base
        ss_lines = [("SS_cons", gc["SS_cons"])]

    sig = {}
    for p in str(r.get("pairs") or "").split(","):
        m = re.match(r"(\d+)-(\d+):([0-9.eE+-]+)", p)
        if m:
            sig[tuple(sorted((int(m.group(1)), int(m.group(2)))))] = m.group(3)
    allp = []
    for name, ss in ss_lines:
        allp += [(i, j, name) for i, j in prereg.pairs_of(ss)]
    hel = prereg.helices([(i, j) for i, j, _ in allp])
    # R-scape lists every significant pair; only those in the frozen structure count
    outside = sorted(p for p in sig if p not in hel)
    sig = {p: e for p, e in sig.items() if p in hel}

    qrow = seqs[row]
    colpos, k = {}, 0
    for col, c in enumerate(qrow, 1):
        if c.isalpha():
            colpos[col] = (igr0 - 1 + f + k * step, c.upper())
            k += 1
    chrom = parts[1]
    with open(os.path.join(out, tag + ".pairs.tsv"), "w", encoding="utf-8") as fh:
        fh.write("helix\tcol_i\tcol_j\tcontig\tpos_i\tbase_i\tpos_j\tbase_j\tevalue\tline\n")
        for i, j, line in sorted(allp, key=lambda p: (hel[(p[0], p[1])], p[0])):
            pi, bi = colpos.get(i, ("", "-"))
            pj, bj = colpos.get(j, ("", "-"))
            fh.write(f"{hel[(i, j)]}\t{i}\t{j}\t{chrom}\t{pi}\t{bi}\t{pj}\t{bj}\t"
                     f"{sig.get((i, j), '')}\t{line}\n")
    seen = sorted({ln.strip() for ln in open(seenf, encoding="utf-8") if ln.strip()})
    with open(os.path.join(out, tag + ".seen.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(seen) + "\n")
    shutil.copyfile(frozen, os.path.join(out, tag + ".cacofold.sto"))

    leads = os.path.join(out, "leads.tsv")
    head = "lead\tquery_row\tstrand\tsequences\tgenomes\tbp\tsig_bp\texpected\tsig_pairs\n"
    keep = []
    if os.path.exists(leads):
        keep = [ln for ln in open(leads, encoding="utf-8").readlines()[1:]
                if ln.split("\t")[0] != tag]
    line = "\t".join([tag, qname, "+" if step == 1 else "-", str(len(order)), str(len(seen)),
                      str(len(allp)), str(len(sig)), str(r.get("expected", "")),
                      ",".join(f"{i}-{j}" for i, j in sorted(sig))]) + "\n"
    with open(leads + ".part", "w", encoding="utf-8") as fh:
        fh.write(head + "".join(keep) + line)
    os.replace(leads + ".part", leads)
    print(f"{tag}: {len(allp)} pairs in {max(hel.values()) if hel else 0} helices, "
          f"{len(sig)} significant (expected {r.get('expected', '')}), "
          f"{len(outside)} significant pairs outside it, {len(order)} rows, "
          f"query row {qname}, {len(seen)} genomes seen")


if __name__ == "__main__":
    main()
