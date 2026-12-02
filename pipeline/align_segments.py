#!/usr/bin/env python3
"""Align each segment's homologs and test them for RNA structure covariation.

Usage: align_segments.py [--jobs N] [--budget SECONDS] [--max-len 600]
                         [--min-seqs 5] [--mode fold|plain] [--ids FILE]
                         <query dir> [segment ids...]

For <query dir>/seg/<id>.fa: MAFFT L-INS-i, then Stockholm (esl-reformat), then
R-scape. An existing aln/<id>.sto is reused. --mode fold (the default) runs
CaCoFold and writes <id>.cacofold.sto, <id>.rscape.out and <id>.json; --mode
plain runs only the all-pairs test and writes <id>.plain.out and
<id>.plain.json. Segment ids come from the arguments, from --ids (one per
line), or else from segments.tsv.
Segments longer than --max-len or with fewer than --min-seqs unique sequences
get a json with status 'skipped:...'. Finished segments are not redone, and no
new segment starts after the budget.
"""
import concurrent.futures as cf
import csv
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rscape_run  # noqa: E402

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
MAFFT = "mafft"
ESL_REFORMAT = os.path.join(ENV, "esl-reformat")


def result_path(qdir, seg, mode):
    return os.path.join(qdir, "aln", seg + (".json" if mode == "fold" else ".plain.json"))


def one(qdir, seg, max_len, min_seqs, mode):
    adir = os.path.join(qdir, "aln")
    done = result_path(qdir, seg, mode)
    if os.path.exists(done):
        return None
    fa = os.path.join(qdir, "seg", seg + ".fa")
    names, lens = [], []
    with open(fa, encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].strip())
                lens.append(0)
            else:
                lens[-1] += len(line.strip())
    res = {"segment": seg, "nseq_in": len(names), "max_len": max(lens) if lens else 0,
           "mode": mode}
    if len(names) < min_seqs:
        res["status"] = "skipped:few"
    elif res["max_len"] > max_len:
        res["status"] = "skipped:long"
    else:
        t0 = time.time()
        afa = os.path.join(adir, seg + ".afa")
        sto = os.path.join(adir, seg + ".sto")
        p = None
        if not os.path.exists(sto):
            p = align(fa, afa, sto)
        if p is not None and p[0] != "ok":
            res["status"] = p[0]
        else:
            r = rscape_run.run_one(sto, adir, mode, rscape_run.RSCAPE)
            res.update(r)
            res["segment"] = seg
        res["seconds"] = round(time.time() - t0, 1)
    with open(done + ".part", "w", encoding="utf-8") as fh:
        json.dump(res, fh)
    os.replace(done + ".part", done)
    return res


def align(fa, afa, sto):
    """MAFFT L-INS-i to aligned FASTA, then Stockholm; returns (status,)."""
    with open(afa, "w", encoding="ascii") as out:
        p = subprocess.run([MAFFT, "--localpair", "--maxiterate", "1000", "--quiet",
                            "--thread", "1", "--preservecase", fa],
                           stdout=out, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        return (f"mafft:{p.returncode}",)
    with open(sto + ".part", "w", encoding="ascii") as out:
        p = subprocess.run([ESL_REFORMAT, "--informat", "afa", "-u", "stockholm", afa],
                           stdout=out, stderr=subprocess.PIPE, text=True)
    os.remove(afa)
    if p.returncode != 0:
        return (f"reformat:{p.returncode}",)
    os.replace(sto + ".part", sto)
    return ("ok",)


def main():
    argv = sys.argv[1:]
    jobs, budget, max_len, min_seqs, mode, ids = 3, None, 600, 5, "fold", None
    while argv and argv[0].startswith("--"):
        opt, val, argv = argv[0], argv[1], argv[2:]
        if opt == "--jobs":
            jobs = int(val)
        elif opt == "--budget":
            budget = float(val)
        elif opt == "--max-len":
            max_len = int(val)
        elif opt == "--min-seqs":
            min_seqs = int(val)
        elif opt == "--mode":
            mode = val
        elif opt == "--ids":
            ids = val
        else:
            raise SystemExit(f"unknown option {opt}")
    qdir, segs = argv[0], argv[1:]
    os.makedirs(os.path.join(qdir, "aln"), exist_ok=True)
    if ids:
        with open(ids, encoding="utf-8") as fh:
            segs = segs + [ln.strip() for ln in fh if ln.strip()]
    if not segs:
        with open(os.path.join(qdir, "segments.tsv"), encoding="utf-8") as fh:
            segs = [r["segment"] for r in csv.DictReader(fh, delimiter="\t")]
    todo = [s for s in segs if not os.path.exists(result_path(qdir, s, mode))]
    t0 = time.time()
    print(f"{qdir}: {len(todo)} of {len(segs)} segments to do", file=sys.stderr, flush=True)
    n = 0
    with cf.ThreadPoolExecutor(jobs) as ex:
        pending = set()
        it = iter(todo)
        stopped = False
        while True:
            while not stopped and len(pending) < jobs:
                if budget and time.time() - t0 > budget:
                    stopped = True
                    break
                s = next(it, None)
                if s is None:
                    stopped = True
                    break
                pending.add(ex.submit(one, qdir, s, max_len, min_seqs, mode))
            if not pending:
                break
            done, pending = cf.wait(pending, return_when=cf.FIRST_COMPLETED)
            n += len(done)
            for d in done:
                d.result()
    left = len([s for s in segs if not os.path.exists(result_path(qdir, s, mode))])
    print(f"{qdir}: {n} {mode} done this run, {left} left", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
