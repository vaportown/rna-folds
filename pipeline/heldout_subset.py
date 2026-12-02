#!/usr/bin/env python3
"""Re-score a held-out test on the hits least like the prediction's sequences.

Usage: heldout_subset.py <prereg dir> <lead> <test dir> [max id ...]

A sensitivity analysis, not part of the frozen test (prereg/README.md): it
asks whether the covariation prereg_test.py found depends on held-out hits
nearly identical to rows of the frozen alignment. For each threshold (default
0.90 0.85 0.80) it keeps the hits whose identity to their nearest frozen row
(heldout_overlap.py's overlap.tsv, max_id) is below it, maps the frozen pairs
into the test's own alignment exactly as prereg_test.py does (aligned.sto,
match columns, through the query row), and runs R-scape 2.0.4.a in given mode
on that subset. Writes <test dir>/subset_<id>.sto and R-scape's output, and
<test dir>/subset.tsv: per threshold the sequences kept, the significant
frozen pairs with their helices, and the pairs expected to covary.
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prereg  # noqa: E402
import prereg_test  # noqa: E402
import rscape_run  # noqa: E402


def main():
    argv = sys.argv[1:]
    if len(argv) < 3:
        raise SystemExit(__doc__)
    pdir, lead, wdir = argv[:3]
    cuts = [float(x) for x in argv[3:]] or [0.90, 0.85, 0.80]

    leads = {r["lead"]: r for r in csv.DictReader(open(os.path.join(pdir, "leads.tsv")), delimiter="\t")}
    qrow = leads[lead]["query_row"]
    _, seqs, _ = prereg.read_sto(os.path.join(pdir, lead + ".cacofold.sto"))
    span, sub = qrow.split("|")[2].split("/")
    igr0 = int(span.split("-")[0])
    f0, t0 = (int(x) for x in sub.split("-"))
    step = 1 if t0 >= f0 else -1
    qlen = sum(1 for c in seqs[qrow] if c.isalpha())
    qpos = [igr0 - 1 + f0 + k * step for k in range(qlen)]
    frozen = [(int(r["helix"]), int(r["pos_i"]), int(r["pos_j"]))
              for r in csv.DictReader(open(os.path.join(pdir, lead + ".pairs.tsv")), delimiter="\t")
              if r["pos_i"] and r["pos_j"]]

    names, aseq, gc = prereg.read_sto(os.path.join(wdir, "aligned.sto"))
    match = [k for k, c in enumerate(gc.get("RF", "")) if c not in ".~"]
    col_of, k = {}, 0
    for cidx, c in enumerate(aseq["QUERY"]):
        if c.isalpha():
            col_of[qpos[k]] = cidx
            k += 1
    mpos = {cidx: m + 1 for m, cidx in enumerate(match)}
    mapped = []
    for h, pi, pj in frozen:
        ci, cj = col_of.get(pi), col_of.get(pj)
        if ci in mpos and cj in mpos:
            a, b = sorted((mpos[ci], mpos[cj]))
            mapped.append((a, b, h))
    helix_of = {(a, b): h for a, b, h in mapped}
    ss = prereg_test.wuss([(a, b) for a, b, _ in mapped], len(match))

    maxid = {r["hit"]: float(r["max_id"])
             for r in csv.DictReader(open(os.path.join(wdir, "overlap.tsv")), delimiter="\t")}
    rows = []
    for cut in cuts:
        keep = [n for n in names if n != "QUERY" and maxid.get(n, 1.0) < cut]
        tag = f"subset_{int(round(cut * 100))}"
        sto = os.path.join(wdir, tag + ".sto")
        width = max(len(n) for n in names) + 2
        with open(sto, "w", encoding="ascii") as fh:
            fh.write("# STOCKHOLM 1.0\n")
            for n in keep:
                fh.write(n.ljust(width) + "".join(aseq[n][c] for c in match).upper() + "\n")
            fh.write("#=GC SS_cons".ljust(width) + ss + "\n//\n")
        rec = {"max_id_below": cut, "nseq": len(keep), "avgid": "", "sig_frozen": "",
               "sig_helices": "", "expected": "", "status": ""}
        if len(keep) >= 2:
            r = rscape_run.run_one(sto, wdir, "given", rscape_run.RSCAPE)
            rec.update(avgid=r.get("avgid", ""), expected=r.get("expected", ""),
                       status=r.get("status", ""))
            sig = []
            for p in str(r.get("pairs") or "").split(","):
                m = re.match(r"(\d+)-(\d+):([0-9.eE+-]+)", p)
                if m:
                    key = tuple(sorted((int(m.group(1)), int(m.group(2)))))
                    if key in helix_of:
                        sig.append((key, helix_of[key], m.group(3)))
            per = {}
            for _, h, _ in sig:
                per[h] = per.get(h, 0) + 1
            rec["sig_frozen"] = ",".join(f"{a}-{b}:{e}(h{h})" for (a, b), h, e in sig)
            rec["sig_helices"] = ",".join(f"h{h}:{n}" for h, n in sorted(per.items()))
        rows.append(rec)
        print(f"{lead} max_id<{cut:.2f}: {rec['nseq']} seqs, avgid {rec['avgid']}, "
              f"expected {rec['expected']}, significant {rec['sig_helices'] or 'none'} "
              f"{rec['sig_frozen']}")
    with open(os.path.join(wdir, "subset.tsv"), "w", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
