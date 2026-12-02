#!/usr/bin/env python3
"""Freeze a lead's predicted structure before new sequences are searched.

Usage: prereg.py <out dir> <result dir>...

<result dir> is an expansion's work directory (<query>/<exp>/<segment>, with
r<N>.sto and fold/r<N>.cacofold.sto, and <segment>.json beside it). For each,
writes into <out dir>:

- <tag>.pairs.tsv: every base pair of the CaCoFold structure, as alignment
  columns and as positions on the query genome (contig, coordinate and base of
  each side), with its R-scape E-value when the pair covaried significantly,
  and its helix (pairs stacked at most 3 columns apart on both sides, nested);
- <tag>.seen.txt: the genomes whose sequences made the prediction, so later
  sequences from any other genome are held out;
- <tag>.cacofold.sto: the alignment and structure as they stood;
- a line per lead in <out dir>/leads.tsv: R-scape's counts (base pairs,
  significant pairs, pairs expected to covary given the alignment's variation).

Positions on the query genome let any later alignment that holds the query
segment be scored against the frozen pairs, whatever its columns.

--coding (first argument): the result directories are coding-window controls
(<query>/cdsctl/<run>/<window>, from dense_controls.sh). The window's
coordinates come from <query>/cdsctl/windows.tsv. A window is reported and
skipped, instead of stopping the freeze, when its run has no CaCoFold
structure or its query gene is missing. A gene-family database names its
genes acc|contig|start-end in gene orientation, so for a gene on the - strand
the recorded positions label the query row's residues rather than give genome
coordinates. prereg_test.py maps them the same way, so the test is unaffected.
"""
import csv
import json
import os
import re
import shutil
import sys

OPEN, CLOSE = "<([{", ">)]}"


def read_sto(path):
    seqs, order, gc = {}, [], {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("//"):
                continue
            if line.startswith("#=GC "):
                _, tag, val = line.split(None, 2)
                gc[tag] = gc.get(tag, "") + val
            elif not line.startswith("#"):
                name, val = line.split(None, 1)
                if name not in seqs:
                    order.append(name)
                    seqs[name] = ""
                seqs[name] += val.strip()
    return order, seqs, gc


def pairs_of(ss):
    """Base pairs (i, j), 1-based columns, of one WUSS line (any bracket kind,
    and Aa-style pseudoknot letters)."""
    stacks, out = {}, []
    for k, c in enumerate(ss, 1):
        if c in OPEN:
            stacks.setdefault(c, []).append(k)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            out.append((stacks[o].pop(), k))
        elif c.isalpha() and c.isupper():
            stacks.setdefault(c, []).append(k)
        elif c.isalpha() and c.islower():
            out.append((stacks[c.upper()].pop(), k))
    return out


def helices(pairs):
    """Helix number per pair: consecutive pairs (sorted by i) joined when both
    sides are at most 3 columns apart and nested."""
    ps = sorted(pairs)
    hid, out, prev = 0, {}, None
    for i, j in ps:
        if prev and 0 < i - prev[0] <= 3 and 0 < prev[1] - j <= 3:
            out[(i, j)] = hid
        else:
            hid += 1
            out[(i, j)] = hid
        prev = (i, j)
    return out


def main():
    argv = sys.argv[1:]
    coding = argv[:1] == ["--coding"]
    argv = argv[1:] if coding else argv
    if len(argv) < 2:
        raise SystemExit(__doc__)
    out = argv[0]
    os.makedirs(out, exist_ok=True)
    leads = []
    windows = {}
    for rdir in argv[1:]:
        rdir = rdir.rstrip("/")
        seg = os.path.basename(rdir)
        expdir = os.path.dirname(rdir)
        qdir = os.path.dirname(expdir)
        if coding:
            qdir = os.path.dirname(qdir)          # past cdsctl/
        qn = os.path.basename(qdir).split("-")[0]
        tag = f"{qn}_{seg}"
        summ = json.load(open(rdir + ".json", encoding="utf-8"))
        rnd = summ["rounds"][-1]["round"]
        fold = summ.get("fold") or {}
        sto = os.path.join(rdir, "fold", f"r{rnd}.cacofold.sto")
        if coding and not os.path.exists(sto):
            print(f"{tag}: skipped, no CaCoFold structure (round {rnd}, {summ.get('status')})")
            continue
        order, seqs, gc = read_sto(sto)
        sig = {}
        for p in (fold.get("pairs") or "").split(","):
            m = re.match(r"(\d+)-(\d+):([0-9.eE+-]+)", p)
            if m:
                sig[(int(m.group(1)), int(m.group(2)))] = m.group(3)
        allp = []
        for tagname, ss in gc.items():
            if tagname.startswith("SS_cons"):
                allp += [(i, j, tagname) for i, j in pairs_of(ss)]
        hel = helices([(i, j) for i, j, _ in allp])
        missing = [p for p in sig if p not in hel]
        if missing and coding:
            print(f"{tag}: skipped, significant pairs {missing} are not in the structure")
            continue
        if missing:
            raise SystemExit(f"{tag}: significant pairs {missing} are not in the structure")
        # the query row: from the query genome (chrom.txt holds its
        # accession), overlapping the segment; the first such row
        acc = open(os.path.join(qdir, "chrom.txt"), encoding="utf-8").read().split()[0]
        if coding:
            wtsv = os.path.join(qdir, "cdsctl", "windows.tsv")
            if wtsv not in windows:
                windows[wtsv] = {r["id"]: r for r in csv.DictReader(
                    open(wtsv, encoding="utf-8"), delimiter="\t")}
            w = windows[wtsv][seg]
            s0, s1 = sorted((int(w["start"]), int(w["end"])))
        else:
            m = re.match(r"q\d+_(\d+)_(\d+)", seg)
            s0, s1 = sorted((int(m.group(1)), int(m.group(2))))
        qrow = None
        for name in order:
            parts = name.split("|")
            if len(parts) < 3 or parts[0] != acc:
                continue
            span, sub = parts[2].split("/")
            a, b = (int(x) for x in span.split("-"))
            if a <= s1 and b >= s0:
                qrow = name
                break
        if not qrow and coding:
            print(f"{tag}: skipped, no row of {acc} overlaps {s0}-{s1}")
            continue
        if not qrow:
            raise SystemExit(f"{tag}: no row of {acc} overlaps {s0}-{s1}")
        chrom = qrow.split("|")[1]
        span, sub = qrow.split("|")[2].split("/")
        igr0 = int(span.split("-")[0])
        f, t = (int(x) for x in sub.split("-"))
        step = 1 if t >= f else -1
        row = seqs[qrow]
        colpos, k = {}, 0
        for col, c in enumerate(row, 1):
            if c.isalpha():
                colpos[col] = (igr0 - 1 + f + k * step, c.upper())
                k += 1
        with open(os.path.join(out, tag + ".pairs.tsv"), "w", encoding="utf-8") as fh:
            fh.write("helix\tcol_i\tcol_j\tcontig\tpos_i\tbase_i\tpos_j\tbase_j\tevalue\tline\n")
            for i, j, line in sorted(allp, key=lambda p: (hel[(p[0], p[1])], p[0])):
                pi, bi = colpos.get(i, ("", "-"))
                pj, bj = colpos.get(j, ("", "-"))
                fh.write(f"{hel[(i, j)]}\t{i}\t{j}\t{chrom}\t{pi}\t{bi}\t{pj}\t{bj}\t"
                         f"{sig.get((i, j), '')}\t{line}\n")
        genomes = sorted({n.split("|")[0] for n in order})
        with open(os.path.join(out, tag + ".seen.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(genomes) + "\n")
        shutil.copyfile(sto, os.path.join(out, tag + ".cacofold.sto"))
        strand = "+" if step == 1 else "-"
        leads.append([tag, qrow, strand, str(len(order)), str(len(genomes)),
                      str(fold.get("bp", "")), str(fold.get("sig_bp", "")),
                      str(fold.get("expected", "")), ",".join(f"{i}-{j}" for i, j in sorted(sig))])
        print(f"{tag}: {len(allp)} pairs in {max(hel.values()) if hel else 0} helices, "
              f"{len(sig)} significant, query row {qrow} ({strand}), {len(genomes)} genomes seen")
    with open(os.path.join(out, "leads.tsv"), "w", encoding="utf-8") as fh:
        fh.write("lead\tquery_row\tstrand\tsequences\tgenomes\tbp\tsig_bp\texpected\tsig_pairs\n")
        for r in leads:
            fh.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
