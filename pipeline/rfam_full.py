#!/usr/bin/env python3
"""Scan segments that show covariation against all of Rfam.

Usage: rfam_full.py <query dir> <Rfam dir> [--min-sig 1] [--cpu 2] [--exp NAME]
                    [--evalue 1e-5 | --ga]

Takes every segment with at least --min-sig significantly covarying pairs in
any test: the CaCoFold result aln/<id>.json (pairs of its structure), else the
all-pairs result aln/<id>.plain.json, or, with --exp NAME, the last round of
its homolog expansion <NAME>/<id>.json. It writes the query sequence (the first
record of seg/<id>.fa) of one orientation per IGR segment to rfam_full.fa,
since cmscan searches both strands, and runs cmscan with clan competition,
reporting hits with E <= --evalue. Output: <query dir>/rfam_full.tbl (cmscan
--fmt 2).

The E-value cutoff replaced Rfam's gathering thresholds (--ga), which are set
for whole elements and miss the partial ones that IGR segments often hold: in
O. oeni, 8 T-box segments scored 28 to 89 bits against RF00230 (gathering
threshold 93 bits) and passed as unknown candidates.
"""
import json
import os
import subprocess
import sys

CMSCAN = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "cmscan")


def main():
    argv = sys.argv[1:]
    opts = {"--min-sig": 1, "--cpu": 2, "--exp": "", "--evalue": 1e-5}
    ga = "--ga" in argv
    argv = [a for a in argv if a != "--ga"]
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = type(opts[x])(argv.pop(0))
        else:
            pos.append(x)
    qdir, rfam = pos
    adir = os.path.join(qdir, "aln")
    sig = {}
    for f in sorted(os.listdir(adir)) if os.path.isdir(adir) else ():
        if not f.endswith(".json"):
            continue
        plain = f.endswith(".plain.json")
        seg = f[:-len(".plain.json")] if plain else f[:-len(".json")]
        r = json.load(open(os.path.join(adir, f), encoding="utf-8"))
        if r.get("status") != "ok":
            continue
        sig[seg] = max(sig.get(seg, 0), int(r.get("sig_all" if plain else "sig_bp") or 0))
    if opts["--exp"]:
        edir = os.path.join(qdir, opts["--exp"])
        for f in sorted(os.listdir(edir)) if os.path.isdir(edir) else ():
            if not f.endswith(".json"):
                continue
            rounds = [r for r in json.load(open(os.path.join(edir, f), encoding="utf-8"))
                      .get("rounds", []) if r.get("status") == "ok"]
            if rounds:
                seg = f[:-len(".json")]
                sig[seg] = max(sig.get(seg, 0), int(rounds[-1].get("sig_all") or 0))
    base = {}
    for seg in sorted(sig):
        if sig[seg] >= opts["--min-sig"]:
            b = seg[:-2] if seg.endswith(("_f", "_r")) else seg
            base.setdefault(b, seg)
    picked = [seg for seg in base.values()
              if os.path.exists(os.path.join(qdir, "seg", seg + ".fa"))]
    fa = os.path.join(qdir, "rfam_full.fa")
    with open(fa, "w", encoding="ascii") as out:
        for seg in picked:
            with open(os.path.join(qdir, "seg", seg + ".fa"), encoding="ascii") as fh:
                fh.readline()
                seq = fh.readline().strip()
            out.write(f">{seg}\n{seq}\n")
    tbl = os.path.join(qdir, "rfam_full.tbl")
    if picked:
        cut = ["--cut_ga"] if ga else ["-E", str(opts["--evalue"])]
        subprocess.run([CMSCAN, "--cpu", str(opts["--cpu"]), "--rfam", *cut, "--nohmmonly",
                        "--fmt", "2", "--clanin", os.path.join(rfam, "Rfam.clanin"), "--oclan",
                        "--tblout", tbl + ".part", "-o", os.devnull,
                        os.path.join(rfam, "Rfam.cm"), fa], check=True)
        os.replace(tbl + ".part", tbl)
    hits = sum(1 for ln in open(tbl, encoding="utf-8") if not ln.startswith("#")) if picked else 0
    print(f"{qdir}: {len(picked)} segments scanned, {hits} Rfam hits", file=sys.stderr)


if __name__ == "__main__":
    main()
