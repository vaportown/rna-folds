#!/usr/bin/env python3
"""Score a frozen prediction (prereg.py) on held-out sequences.

Usage: prereg_test.py <prereg dir> <lead> <work dir> <candidates.fa> [--label NAME] [--E 1e-5]

<candidates.fa> holds sequences that may contain the lead's motif: a gene's
leaders (leaders.py; names acc|contig|from-to|strand), IGR records (acc|contig|from-to)
or a later expansion's hits. The test follows prereg/README.md:

1. Held out: sequences from genomes not in <lead>.seen.txt.
2. Homologs: hits of a model of the frozen alignment built without its structure
   (cmbuild --noss), searched as profile HMM only (cmsearch --hmmonly, E below --E
   in the pipeline's -Z 353.2 search space), the best hit per sequence. Neither the
   search nor the alignment sees the frozen structure.
3. Alignment: the hits and the query segment (the frozen alignment's query row,
   to map columns) aligned to the same model (cmalign), match columns kept.
4. The frozen pairs are mapped onto the new columns through the query row's
   genome positions; the query row is then dropped, so only held-out sequences
   count, and R-scape 2.0.4.a tests the mapped pairs as the given structure
   (rscape_run.py --mode given): significant pairs, and the number of pairs
   expected to covary given the held-out sequences' variation (its power).
5. Verdict: supported (2 or more frozen pairs significant, 2 of them in one frozen
   helix), not supported (3 or more expected, at most 1 significant), or untested.

A hit identical to a row of the frozen alignment (one sequence contains the
other, over at least 90% of the hit) is not held out either, whatever its
genome: it adds no sequence the prediction did not see. Such hits are listed in
identical.txt and counted in the results' identical column.

The search runs on <candidates.fa> as it is and drops hits from seen genomes
afterwards; with -Z fixed, E-values do not depend on the file's size, so this
equals searching the held-out sequences alone. A large indexed database (an
esl-sfetch .ssi beside it, e.g. data/work/dense/terriglobia.fa) is therefore
searched in place, and only the hits are fetched from it.

Writes <work dir>/<label>/ (the held-out hits, the alignment with the mapped
structure, R-scape's output) and appends one row to <work dir>/results.tsv.
"""
import csv
import fcntl
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import expand  # noqa: E402
import genome_io  # noqa: E402
import prereg  # noqa: E402
import rscape_run  # noqa: E402

PK = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
BRACKETS = [("<", ">"), ("(", ")"), ("[", "]"), ("{", "}")] + [(c, c.lower()) for c in PK]


def wuss(pairs, n):
    """WUSS line of length n for 1-based (i, j) pairs; crossing pairs get other
    bracket kinds, then pseudoknot letters."""
    kinds = []                       # per kind: list of pairs already in it
    ss = ["."] * n
    for i, j in sorted(pairs):
        for k, (o, c) in enumerate(BRACKETS):
            while len(kinds) <= k:
                kinds.append([])
            if all(not (a < i < b < j or i < a < j < b) for a, b in kinds[k]):
                kinds[k].append((i, j))
                ss[i - 1], ss[j - 1] = o, c
                break
    return "".join(ss)


def read_fasta_ordered(path):
    out, name, buf = [], None, []
    for ln in open(path, encoding="ascii", errors="replace"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf).upper().replace("U", "T")))
            name, buf = ln[1:].split()[0], []
        elif ln:
            buf.append(ln.strip())
    if name is not None:
        out.append((name, "".join(buf).upper().replace("U", "T")))
    return out


def headers(path):
    with open(path, encoding="ascii", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                yield ln[1:].split()[0]


def fetch_seqs(path, names):
    """Sequences of some records of a FASTA file: with esl-sfetch when the file
    has an index, else by reading it."""
    names = set(names)
    if not names:
        return {}
    if os.path.exists(path + ".ssi"):
        p = subprocess.run([os.path.join(os.path.dirname(expand.CMSEARCH), "esl-sfetch"), "-f",
                            path, "-"], input="\n".join(sorted(names)) + "\n",
                           capture_output=True, text=True, check=True)
        out, name, buf = {}, None, []
        for ln in p.stdout.splitlines():
            if ln.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper().replace("U", "T")
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
        if name:
            out[name] = "".join(buf).upper().replace("U", "T")
        return out
    return {n: s for n, s in read_fasta_ordered(path) if n in names}


def genome_span(name, f, t):
    """Genome coordinates (from, to; to < from on the minus strand) of positions
    f..t (1-based, t < f for a minus-strand hit) of a candidate sequence."""
    parts = name.split("|")
    a, b = (int(x) for x in parts[2].split("/")[0].split("-"))
    gstrand = parts[3] if len(parts) > 3 else "+"
    if gstrand == "+":
        return a + f - 1, a + t - 1
    return b - f + 1, b - t + 1


def main():
    argv = sys.argv[1:]
    opts = {"--label": None, "--E": "1e-5"}
    pos = []
    i = 0
    while i < len(argv):
        if argv[i] in opts:
            opts[argv[i]] = argv[i + 1]
            i += 2
        else:
            pos.append(argv[i])
            i += 1
    if len(pos) != 4:
        raise SystemExit(__doc__)
    pdir, lead, work, cand = pos
    label = opts["--label"] or os.path.basename(cand).rsplit(".", 1)[0]
    wdir = os.path.join(work, lead, label)
    os.makedirs(wdir, exist_ok=True)

    leads = {r["lead"]: r for r in csv.DictReader(open(os.path.join(pdir, "leads.tsv")), delimiter="\t")}
    qrow = leads[lead]["query_row"]
    seen = {ln.strip() for ln in open(os.path.join(pdir, lead + ".seen.txt")) if ln.strip()}
    frozen_sto = os.path.join(pdir, lead + ".cacofold.sto")
    order, seqs, _ = prereg.read_sto(frozen_sto)
    row = seqs[qrow]
    fro = ["".join(c for c in seqs[n] if c.isalpha()).upper().replace("U", "T") for n in order]

    def identical(x):
        return any(x in f or (f in x and len(f) >= 0.9 * len(x)) for f in fro)
    span, sub = qrow.split("|")[2].split("/")
    igr0 = int(span.split("-")[0])
    f0, t0 = (int(x) for x in sub.split("-"))
    step = 1 if t0 >= f0 else -1
    qseq = "".join(c for c in row if c.isalpha()).upper().replace("U", "T")
    qpos = [igr0 - 1 + f0 + k * step for k in range(len(qseq))]   # genome position per residue
    frozen = []
    for r in csv.DictReader(open(os.path.join(pdir, lead + ".pairs.tsv")), delimiter="\t"):
        if r["pos_i"] and r["pos_j"]:
            frozen.append((int(r["helix"]), int(r["pos_i"]), int(r["pos_j"]), r["evalue"]))

    # 1. held out: candidates from genomes not in seen.txt
    allc = list(headers(cand))
    held = {n for n in allc if n.split("|")[0] not in seen}
    with open(os.path.join(wdir, "heldout.txt"), "w", encoding="ascii") as fh:
        fh.write("".join(n + "\n" for n in sorted(held)))
    # 2. homologs, without the structure; hits from seen genomes are dropped
    cm = os.path.join(wdir, "frozen.noss.cm")
    if not os.path.exists(cm):
        expand.run([expand.CMBUILD, "-F", "--noss", cm, frozen_sto])
    tbl = os.path.join(wdir, "hits.tbl")
    hits = {}
    if held:
        expand.run([expand.CMSEARCH, "--hmmonly", "-Z", "353.2", "-E", opts["--E"], "--cpu", "2",
                    "--tblout", tbl, cm, cand])
        for ln in open(tbl, encoding="ascii"):
            if ln.startswith("#"):
                continue
            f = ln.split()
            name, sf, st, score = f[0], int(f[7]), int(f[8]), float(f[14])
            if name not in held:
                continue
            if name not in hits or score > hits[name][2]:
                hits[name] = (sf, st, score, f[15])
    seqd = fetch_seqs(cand, hits)
    afa = os.path.join(wdir, "hits.fa")
    same = []
    with open(afa, "w", encoding="ascii") as fh:
        fh.write(f">QUERY\n{qseq}\n")
        for n, (sf, st, _, _) in list(hits.items()):
            s = seqd[n]
            sub_nt = s[sf - 1:st] if sf <= st else genome_io.revcomp(s[st - 1:sf])
            if identical(sub_nt.upper().replace("U", "T")):
                same.append(n)
                del hits[n]
                continue
            g1, g2 = genome_span(n, sf, st)
            acc, contig = n.split("|")[:2]
            fh.write(f">{acc}|{contig}|{g1}-{g2}\n{sub_nt}\n")
    with open(os.path.join(wdir, "identical.txt"), "w", encoding="ascii") as fh:
        fh.write("".join(n + "\n" for n in sorted(same)))
    res = {"lead": lead, "label": label, "candidates": len(allc), "heldout": len(held),
           "hits": len(hits), "genomes": len({n.split("|")[0] for n in hits}),
           "identical": len(same), "mapped": 0,
           "frozen_pairs": len(frozen), "nseq": "", "avgid": "", "sig_frozen": "",
           "sig_helices": "", "expected": "", "verdict": "untested", "status": ""}
    if len(hits) >= 2:
        # 3. align; keep match columns
        sto = os.path.join(wdir, "aligned.sto")
        expand.run([expand.CMALIGN, "--cpu", "2", "-o", sto, cm, afa])
        names, aseq, gc = prereg.read_sto(sto)
        rf = gc.get("RF", "")
        match = [k for k, c in enumerate(rf) if c not in ".~"]
        # 4. map the frozen pairs through the query row
        col_of, k = {}, 0
        for cidx, c in enumerate(aseq["QUERY"]):
            if c.isalpha():
                col_of[qpos[k]] = cidx
                k += 1
        mpos = {cidx: m + 1 for m, cidx in enumerate(match)}
        mapped = []
        for h, pi, pj, ev in frozen:
            ci, cj = col_of.get(pi), col_of.get(pj)
            if ci in mpos and cj in mpos:
                a, b = sorted((mpos[ci], mpos[cj]))
                mapped.append((a, b, h))
        res["mapped"] = len(mapped)
        test = os.path.join(wdir, "test.sto")
        ss = wuss([(a, b) for a, b, _ in mapped], len(match))
        width = max(len(n) for n in names) + 2
        with open(test, "w", encoding="ascii") as fh:
            fh.write("# STOCKHOLM 1.0\n")
            for n in names:
                if n == "QUERY":
                    continue
                fh.write(n.ljust(width) + "".join(aseq[n][c] for c in match).upper() + "\n")
            fh.write("#=GC SS_cons".ljust(width) + ss + "\n//\n")
        if mapped:
            r = rscape_run.run_one(test, wdir, "given", rscape_run.RSCAPE)
            res.update(nseq=r.get("nseq", ""), avgid=r.get("avgid", ""),
                       expected=r.get("expected", ""), status=r.get("status", ""))
            helix_of = {(a, b): h for a, b, h in mapped}
            sig = []
            for p in str(r.get("pairs") or "").split(","):
                m = re.match(r"(\d+)-(\d+):([0-9.eE+-]+)", p)
                if m:
                    key = tuple(sorted((int(m.group(1)), int(m.group(2)))))
                    if key in helix_of:
                        sig.append((key, helix_of[key], m.group(3)))
            res["sig_frozen"] = ",".join(f"{a}-{b}:{e}(h{h})" for (a, b), h, e in sig)
            per_helix = {}
            for _, h, _ in sig:
                per_helix[h] = per_helix.get(h, 0) + 1
            res["sig_helices"] = ",".join(f"h{h}:{n}" for h, n in sorted(per_helix.items()))
            exp_ = float(r.get("expected") or 0)
            if len(sig) >= 2 and max(per_helix.values()) >= 2:
                res["verdict"] = "supported"
            elif exp_ >= 3 and len(sig) <= 1:
                res["verdict"] = "not supported"
    out = os.path.join(work, "results.tsv")
    # tests may finish together: one writer at a time
    with open(out + ".lock", "w", encoding="ascii") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        old = []
        if os.path.exists(out):
            with open(out, encoding="utf-8") as fh:
                old = list(csv.DictReader(fh, delimiter="\t"))
        # rows written before a column existed get it empty
        with open(out + ".part", "w", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(res), delimiter="\t", lineterminator="\n",
                               extrasaction="ignore", restval="")
            w.writeheader()
            w.writerows(old + [res])
        os.replace(out + ".part", out)
    print("\t".join(f"{k}={v}" for k, v in res.items()))


if __name__ == "__main__":
    main()
