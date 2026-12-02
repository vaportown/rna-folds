#!/usr/bin/env python3
"""Run R-scape on Stockholm alignments and summarise the covariation evidence.

Usage: rscape_run.py [--jobs N] [--mode given|fold|plain] [--rscape PATH]
                     <out.tsv> <work dir> <alignment.sto> [...]

plain: test every pair as one set, with no structure (the cheap first pass:
       about 0.5 s of CPU for a 14 x 345 alignment, against 18 s with CaCoFold).

given: test the alignment's own SS_cons as one set and every other pair as a
       second set (-s), with Lancaster aggregation per helix.
fold:  test every pair as one set, then fold the alignment with CaCoFold using
       the significant pairs as constraints (--cacofold), with Lancaster
       aggregation per helix of the CaCoFold structure. The CaCoFold alignment
       is kept as <work dir>/<name>.cacofold.sto.

Significant pairs closer than MIN_SPAN columns are counted apart: R-scape
reports them by default, but they cannot close a hairpin and come mostly from
alignment errors next to gaps.
"""
import concurrent.futures as cf
import os
import re
import shutil
import subprocess
import sys

RSCAPE = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "R-scape")
MIN_SPAN = 4
E_HELIX = 0.05

MSA = re.compile(r"^# MSA (\S+) nseq (\d+) \((\d+)\) alen (\d+) \((\d+)\) "
                 r"avgid ([\d.]+) \(([\d.]+)\) nbpairs (\d+) \((\d+)\)")
ROW1 = re.compile(r"^([*~]?)\t\s*(\d+)\t\s*(\d+)\t(\S+)\t(\S+)\t(\S+)\t(\d+)\t+(\S+)")
ROW2 = re.compile(r"^([*~]?)\t([*~]?)\t\s*(\d+)\t\s*(\d+)\t(\S+)\t(\S+)\t(\S+)\t(\d+)\t+(\S+)")
RM = re.compile(r"^# RM (\S+) (\S+), nbp = (\d+) nbp_cov = (\d+)")
AGG = re.compile(r"^# aggregated (\S+)\s+E-value: (\S+)")
EXP = re.compile(r"^# BPAIRS expected to covary ([\d.]+) \+/- ([\d.]+)")
OBS = re.compile(r"^# BPAIRS observed to covary (\d+)")
NBP = re.compile(r"^# BPAIRS (\d+)\s*$")

FIELDS = ["name", "status", "nseq", "alen", "alen_in", "avgid", "sig_all", "sig_short",
          "stacked", "bp", "sig_bp", "expected", "expected_sd", "observed", "helices",
          "helices_2bp", "helices_sig", "min_helix_e", "pairs", "ss"]


def stacked(pairs):
    """How many pairs (i, j) have a neighbour (i+1, j-1) or (i-1, j+1) in the set."""
    have = set(pairs)
    return sum(1 for i, j in pairs if (i + 1, j - 1) in have or (i - 1, j + 1) in have)


def parse(text, mode):
    """Summarise R-scape stdout. For mode 'given' the power section of the
    given structure is used; for 'fold' that of the CaCoFold structure."""
    out = {k: "" for k in FIELDS}
    want = "given" if mode == "given" else "CaCoFold"
    sec = None          # which power section we are in
    table = None        # which significance table we are in
    pairs1, pairs2 = [], []
    helices, cur = [], None
    ss = []
    for line in text.splitlines():
        m = MSA.match(line)
        if m:
            out.update(nseq=int(m.group(2)), alen=int(m.group(4)), alen_in=int(m.group(5)),
                       avgid=float(m.group(6)))
            continue
        if line.startswith("#       left_pos") or line.startswith("# in_given"):
            table = 1
            continue
        if line.startswith("# in_fold") or line.startswith("# in_CaCoFold"):
            table = 2
            continue
        if line.startswith("# The predicted CaCoFold structure"):
            table = "ss"
            continue
        if line.startswith("# Power analysis of"):
            sec = "given" if "given" in line else "CaCoFold"
            table = None
            continue
        if table == 1:
            m = ROW1.match(line)
            if m:
                pairs1.append((m.group(1), int(m.group(2)), int(m.group(3)), float(m.group(5))))
                continue
        if table == 2:
            m = ROW2.match(line)
            if m:
                pairs2.append((m.group(1), m.group(2), int(m.group(3)), int(m.group(4)),
                               float(m.group(6))))
                continue
        if table == "ss" and line.startswith("# SS_cons "):
            ss.append(line[len("# SS_cons "):].strip())
            continue
        if sec != want:
            continue
        m = NBP.match(line)
        if m:
            out["bp"] = int(m.group(1))
            continue
        m = EXP.match(line)
        if m:
            out["expected"], out["expected_sd"] = float(m.group(1)), float(m.group(2))
            continue
        m = OBS.match(line)
        if m:
            out["observed"] = int(m.group(1))
            continue
        m = RM.match(line)
        if m:
            cur = {"nbp": int(m.group(3)), "cov": int(m.group(4)), "e": None}
            helices.append(cur)
            continue
        m = AGG.match(line)
        if m and cur is not None:
            try:
                cur["e"] = float(m.group(2))
            except ValueError:
                pass
    if mode in ("given", "plain"):
        sig = [p for p in pairs1 if p[2] - p[1] >= MIN_SPAN]
        out["sig_all"] = len(sig)
        out["sig_short"] = len(pairs1) - len(sig)
        if mode == "given":
            out["sig_bp"] = sum(1 for p in sig if p[0] == "*")
        ij = [(p[1], p[2]) for p in sig]
        out["pairs"] = ",".join(f"{i}-{j}:{p[3]:.2g}" for (i, j), p in zip(ij, sig))
    else:
        sig = [p for p in pairs2 if p[3] - p[2] >= MIN_SPAN]
        out["sig_all"] = len(sig)
        out["sig_short"] = len(pairs2) - len(sig)
        out["sig_bp"] = sum(1 for p in sig if p[0] == "*")
        out["ss"] = "".join(ss)
        ij = [(p[2], p[3]) for p in sig]
        out["pairs"] = ",".join(f"{i}-{j}:{p[4]:.2g}{'*' if p[0] == '*' else ''}"
                                for (i, j), p in zip(ij, sig))
    out["stacked"] = stacked(ij)
    out["helices"] = len(helices)
    out["helices_2bp"] = sum(1 for h in helices if h["cov"] >= 2)
    es = [h["e"] for h in helices if h["e"] is not None]
    out["helices_sig"] = sum(1 for e in es if e < E_HELIX)
    out["min_helix_e"] = min(es) if es else ""
    return out


def run_one(sto, work, mode, rscape, timeout=1800):
    name = os.path.basename(sto)
    for suf in (".sto", ".stk"):
        while name.endswith(suf):
            name = name[: -len(suf)]
    # absolute: R-scape runs inside odir, so a relative --outdir would not resolve
    odir = os.path.abspath(os.path.join(work, name + ".rscape"))
    shutil.rmtree(odir, ignore_errors=True)
    os.makedirs(odir)
    cmd = [rscape, "--nofigures", "--lancaster", "--outdir", odir, "--outname", "r"]
    cmd += {"given": ["-s"], "fold": ["--cacofold"], "plain": []}[mode]
    cmd.append(os.path.abspath(sto))
    try:
        p = subprocess.run(cmd, cwd=odir, capture_output=True, text=True, timeout=timeout)
        text, status = p.stdout, ("ok" if p.returncode == 0 else f"exit{p.returncode}")
        if p.returncode != 0:
            with open(os.path.join(work, name + f".{mode}.err"), "w", encoding="utf-8") as fh:
                fh.write(p.stderr[-4000:])
    except subprocess.TimeoutExpired:
        text, status = "", "timeout"
    res = parse(text, mode)
    res["name"], res["status"] = name, status
    if status == "ok" and res["nseq"] == "":
        res["status"] = "noparse"
    suffix = ".rscape.out" if mode != "plain" else ".plain.out"
    with open(os.path.join(work, name + suffix), "w", encoding="utf-8") as fh:
        fh.write(text)
    caco = os.path.join(odir, "r.cacofold.sto")
    if mode == "fold" and os.path.exists(caco):
        os.replace(caco, os.path.join(work, name + ".cacofold.sto"))
    shutil.rmtree(odir, ignore_errors=True)
    return res


def main():
    argv = sys.argv[1:]
    jobs, mode, rscape = 4, "fold", RSCAPE
    while argv and argv[0].startswith("--"):
        opt, val, argv = argv[0], argv[1], argv[2:]
        if opt == "--jobs":
            jobs = int(val)
        elif opt == "--mode":
            mode = val
        elif opt == "--rscape":
            rscape = val
        else:
            raise SystemExit(f"unknown option {opt}")
    out, work, stos = argv[0], argv[1], argv[2:]
    os.makedirs(work, exist_ok=True)
    rows = []
    with cf.ThreadPoolExecutor(jobs) as ex:
        futs = [ex.submit(run_one, s, work, mode, rscape) for s in stos]
        for f in cf.as_completed(futs):
            rows.append(f.result())
    rows.sort(key=lambda r: r["name"])
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\t".join(FIELDS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in FIELDS) + "\n")
    bad = [r["name"] for r in rows if r["status"] != "ok"]
    print(f"{len(rows)} alignments, {len(bad)} not ok", file=sys.stderr)
    for b in bad[:10]:
        print("  not ok:", b, file=sys.stderr)


if __name__ == "__main__":
    main()
