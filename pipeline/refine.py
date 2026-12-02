#!/usr/bin/env python3
"""Search for a motif's homologs with its structure, repeating until the set stops growing.

Usage: refine.py <out dir> <seed.sto> <target.fa>... [--rounds N] [--incE E] [--cpu N]
                 [--norefold] [--deadline EPOCH] [--calparts N]

Each round:
1. cmbuild a covariance model from the current alignment and its SS_cons
   (consensus columns by gap fraction, Infernal's default), cmcalibrate it;
2. cmsearch every target (both strands, Infernal's default filters, E-values in
   the targets' own search space) and keep hits with E <= --incE (default 1e-3);
   hits between --incE and 0.1 are listed as borderline, for the curation by eye;
3. cmalign the kept hits to the model and keep the match columns;
4. unless --norefold, fold that alignment again with R-scape's CaCoFold (the
   significant pairs as constraints), so the structure follows the sequences;
   the result is the next round's alignment.
It stops after --rounds (default 4), or when a round adds no sequence: a hit is
new when it does not overlap, on the same strand, a hit of the round before.

A rerun resumes: a round whose alignment (and refold) and rounds.tsv row exist
is read back, not redone. cmcalibrate runs in --calparts partitions (Infernal's
--ptot/--part, default 12), each saving its scores, and they are merged
(cmcalibrate --merge) when all are done; a run cut short keeps the finished
partitions. On Rfam's tRNA model a three-part calibration merged gave the same
lambda and mu as one run, to five decimals, for 12% more CPU time. With
--deadline (epoch seconds), a partition is not started unless 1.25 times the
median partition so far (5 minutes before the first) is left, and a calibrated
round not within 4 minutes; the run then exits 0 with "deadline near", and the
next run continues where it stopped. The median, not the slowest: one partition
run at background priority took 1,336 s against 158 s for the next, and a guard
on the slowest would have let no later run start one.

Targets are FASTA files indexed with esl-sfetch (the index is made when missing).
Hit names are target/from-to (to < from on the minus strand), as Infernal writes
them, so prereg_test.py and prereg.py can read their genome positions.

Writes <out dir>/r<N>.{cm,tbl,fa,sto} and r<N>.cacofold.sto (and, while a
calibration is unfinished, r<N>.cm.uncal and its partitions r<N>.cm.cal<P>.<k>
with their times in .secs), rounds.tsv (per
round: model length, hits, new hits, genomes, genera, R-scape's counts),
borderline.tsv, and final.sto (the last alignment, with its structure).
"""
import csv
import os
import re
import shutil
import statistics
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prereg  # noqa: E402
import rscape_run  # noqa: E402

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
T = {x: os.path.join(ENV, x) for x in ("cmbuild", "cmcalibrate", "cmsearch", "cmalign",
                                       "esl-sfetch", "esl-alimanip", "esl-reformat")}
TAX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "yield", "tax.tsv")


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode != 0:
        raise SystemExit(f"{os.path.basename(cmd[0])} exit {p.returncode}: {p.stderr[-800:]}")
    return p


def read_tax():
    tax = {}
    if os.path.exists(TAX):
        for ln in open(TAX, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2:
                tax[f[0]] = f[1]
    return tax


def genus_of(tax, acc):
    m = re.search(r"g__([^;]*)", tax.get(acc, ""))
    return m.group(1) if m and m.group(1) else acc


def search(cm, targets, out_tbl, cpu):
    rows = []
    for k, t in enumerate(targets):
        tbl = f"{out_tbl}.{k}"
        if not os.path.exists(tbl):
            run([T["cmsearch"], "--cpu", str(cpu), "--tblout", tbl + ".part", "-E", "0.1",
                 "-o", os.devnull, cm, t])
            os.replace(tbl + ".part", tbl)
        for ln in open(tbl, encoding="ascii"):
            if ln.startswith("#"):
                continue
            f = ln.split()
            rows.append({"target": f[0], "from": int(f[7]), "to": int(f[8]), "strand": f[9],
                         "trunc": f[10], "score": float(f[14]), "evalue": float(f[15]),
                         "db": t})
    return rows


def overlaps(a, b):
    if a["target"] != b["target"] or a["strand"] != b["strand"]:
        return False
    a0, a1 = sorted((a["from"], a["to"]))
    b0, b1 = sorted((b["from"], b["to"]))
    return a0 <= b1 and b0 <= a1


def dedupe(hits):
    """Best hit of each overlapping group (the same region found in two targets)."""
    out = []
    for h in sorted(hits, key=lambda h: h["evalue"]):
        if not any(overlaps(h, o) for o in out):
            out.append(h)
    return out


def fetch(hits, path):
    by_db = {}
    for h in hits:
        by_db.setdefault(h["db"], []).append(h)
    with open(path + ".part", "w", encoding="ascii") as out:
        for db, hs in by_db.items():
            if not os.path.exists(db + ".ssi"):
                run([T["esl-sfetch"], "--index", db])
            coords = path + ".coords"
            with open(coords, "w", encoding="ascii") as fh:
                for h in hs:
                    fh.write(f"{h['target']}/{h['from']}-{h['to']} {h['from']} {h['to']} {h['target']}\n")
            out.write(run([T["esl-sfetch"], "-Cf", db, coords]).stdout)
            os.remove(coords)
    os.replace(path + ".part", path)


def calibrate(cm, src, cpu, parts, deadline):
    """Build <cm> from alignment <src> and calibrate it in <parts> partitions.

    cmbuild writes <cm>.uncal; partition k saves its scores to <cm>.cal<parts>.<k>
    (and its time to .secs); when all exist, --merge calibrates a copy of the
    model, which becomes <cm>. Returns False when the deadline leaves too little
    time for the next partition; the next run goes on from the partitions kept."""
    uncal = cm + ".uncal"
    if not os.path.exists(uncal):
        run([T["cmbuild"], "-F", uncal + ".tmp", src])
        os.replace(uncal + ".tmp", uncal)
    root = f"{cm}.cal{parts}"
    for k in range(1, parts + 1):
        pf = f"{root}.{k}"
        if os.path.exists(pf):
            continue
        if deadline:
            times = [float(open(f"{root}.{j}.secs", encoding="ascii").read()) for j in range(1, parts + 1)
                     if os.path.exists(f"{root}.{j}.secs")]
            need = 1.25 * statistics.median(times) if times else 300
            if deadline - time.time() < need:
                print(f"deadline near: calibration partition {k} of {parts} not started "
                      f"({int(deadline - time.time())} s left, {int(need)} needed)", file=sys.stderr)
                return False
        t0 = time.time()
        run([T["cmcalibrate"], "--cpu", cpu, "--ptot", str(parts), "--part", str(k), "--pfile", pf + ".tmp",
             uncal])
        os.replace(pf + ".tmp", pf)
        with open(pf + ".secs", "w", encoding="ascii") as fh:
            fh.write(f"{time.time() - t0:.0f}\n")
        print(f"calibration partition {k} of {parts}: {time.time() - t0:.0f} s", file=sys.stderr)
    shutil.copyfile(uncal, cm + ".part")
    run([T["cmcalibrate"], "--merge", "--ptot", str(parts), "--proot", root, cm + ".part"])
    os.replace(cm + ".part", cm)
    for k in range(1, parts + 1):
        for x in (f"{root}.{k}", f"{root}.{k}.secs"):
            if os.path.exists(x):
                os.remove(x)
    os.remove(uncal)
    return True


def match_only(sto_in, sto_out):
    """Keep the match columns (RF not '.') of a cmalign alignment, uppercase,
    with the model's SS_cons on them."""
    order, seqs, gc = prereg.read_sto(sto_in)
    rf = gc["RF"]
    cols = [k for k, c in enumerate(rf) if c not in ".~"]
    ss = "".join(gc.get("SS_cons", "." * len(rf))[k] for k in cols)
    ss = ss.replace(":", ".").replace(",", ".").replace("_", ".").replace("-", ".").replace("~", ".")
    width = max(len(n) for n in order) + 2
    with open(sto_out, "w", encoding="ascii") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for n in order:
            fh.write(n.ljust(width) + "".join(seqs[n][k] for k in cols).upper().replace(".", "-") + "\n")
        fh.write("#=GC SS_cons".ljust(width) + ss + "\n//\n")


def main():
    argv = sys.argv[1:]
    opts = {"--rounds": "4", "--incE": "1e-3", "--cpu": "3", "--deadline": "0", "--calparts": "12"}
    flags = {"--norefold": False}
    pos, i = [], 0
    while i < len(argv):
        if argv[i] in opts:
            opts[argv[i]] = argv[i + 1]
            i += 2
        elif argv[i] in flags:
            flags[argv[i]] = True
            i += 1
        else:
            pos.append(argv[i])
            i += 1
    if len(pos) < 3:
        raise SystemExit(__doc__)
    out, seed, targets = pos[0], pos[1], pos[2:]
    os.makedirs(out, exist_ok=True)
    tax = read_tax()
    inc = float(opts["--incE"])
    cpu = opts["--cpu"]
    cur, prev = seed, []
    log = os.path.join(out, "rounds.tsv")
    fields = ["round", "clen", "hits", "new", "genomes", "genera", "borderline", "nseq", "bp",
              "sig_bp", "expected", "pairs"]
    if not os.path.exists(log):
        with open(log, "w", encoding="utf-8") as fh:
            fh.write("\t".join(fields) + "\n")
    logged = {ln.split("\t")[0] for ln in open(log, encoding="utf-8").read().splitlines()[1:]}
    deadline = float(opts["--deadline"])
    border = []
    for n in range(1, int(opts["--rounds"]) + 1):
        cm = os.path.join(out, f"r{n}.cm")
        sto = os.path.join(out, f"r{n}.sto")
        caco = os.path.join(out, f"r{n}.cacofold.sto")
        done = (str(n) in logged and os.path.exists(sto) and os.path.exists(cm) and
                (flags["--norefold"] or os.path.exists(caco)))
        if done:
            rows = search(cm, targets, os.path.join(out, f"r{n}.tbl"), cpu)
            hits = dedupe([r for r in rows if r["evalue"] <= inc])
            border = dedupe([r for r in rows if inc < r["evalue"] <= 0.1 and
                             not any(overlaps(r, h) for h in hits)])
            new = [h for h in hits if not any(overlaps(h, p) for p in prev)]
            print(f"round {n}: done before ({len(hits)} hits, {len(new)} new), read back", file=sys.stderr)
            cur = caco if (not flags["--norefold"] and os.path.exists(caco)) else sto
            if n > 1 and not new:
                break
            prev = hits
            continue
        if not os.path.exists(cm) and not calibrate(cm, cur, cpu, int(opts["--calparts"]), deadline):
            print(f"deadline near: round {n}'s calibration goes on in the next run", file=sys.stderr)
            return
        if deadline and deadline - time.time() < 240:
            print(f"deadline near: round {n} left for the next run ({int(deadline - time.time())} s left, "
                  f"240 needed)", file=sys.stderr)
            return
        clen = re.search(r"^CLEN\s+(\d+)", open(cm, encoding="ascii").read(), re.M).group(1)
        rows = search(cm, targets, os.path.join(out, f"r{n}.tbl"), cpu)
        hits = dedupe([r for r in rows if r["evalue"] <= inc])
        border = dedupe([r for r in rows if inc < r["evalue"] <= 0.1 and
                         not any(overlaps(r, h) for h in hits)])
        new = [h for h in hits if not any(overlaps(h, p) for p in prev)]
        accs = {h["target"].split("|")[0] for h in hits}
        rec = {"round": n, "clen": clen, "hits": len(hits), "new": len(new), "genomes": len(accs),
               "genera": len({genus_of(tax, a) for a in accs}), "borderline": len(border)}
        fa = os.path.join(out, f"r{n}.fa")
        fetch(hits, fa)
        full = os.path.join(out, f"r{n}.full.sto")
        run([T["cmalign"], "--cpu", cpu, "-o", full, cm, fa])
        match_only(full, sto)
        nxt = sto
        if not flags["--norefold"]:
            r = rscape_run.run_one(sto, out, "fold", rscape_run.RSCAPE)
            rec.update({k: r.get(k, "") for k in ("nseq", "bp", "sig_bp", "expected", "pairs")})
            if os.path.exists(caco):
                nxt = caco
        with open(log, "a", encoding="utf-8") as fh:
            fh.write("\t".join(str(rec.get(k, "")) for k in fields) + "\n")
        print("\t".join(f"{k}={rec.get(k, '')}" for k in fields), file=sys.stderr)
        cur = nxt
        if n > 1 and not new:
            break
        prev = hits
    with open(os.path.join(out, "borderline.tsv"), "w", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["target", "from", "to", "strand", "score", "evalue"])
        for b in border:
            w.writerow([b["target"], b["from"], b["to"], b["strand"], b["score"], b["evalue"]])
    with open(cur, encoding="ascii") as src, open(os.path.join(out, "final.sto"), "w", encoding="ascii") as dst:
        dst.write(src.read())


if __name__ == "__main__":
    main()
