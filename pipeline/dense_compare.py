#!/usr/bin/env python3
"""Compare a class-dense second look with the group run, segment by segment.

Usage: dense_compare.py <name> <group> [--table candidates.tsv] <query dir>...

Pairs, for each query: every segment expanded both by the group's run
(<query>/exp_<group>) and against the class-dense database
(<query>/dense_<name>, dense_stage.sh); and every coding-window control
expanded against both gene-family databases (<query>/cdsctl/<name>_sparse and
<query>/cdsctl/<name>_dense, dense_controls.sh). A result's level is
evaluate.py's, the higher of the all-pairs test on the last finished round and
CaCoFold. Prints, for the segments and for the controls, the level in the
sparse run against the level in the dense run, the median homolog count and
genera in each, and every item whose level changes across L3. --table adds a
candidate table's annotation (candidates.py) to the segments listed.
"""
import csv
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import exp_view, level  # noqa: E402

ANNOT = ("rfam_full", "control", "annot_rna", "class", "gene_share", "query_product")


def view(path):
    """(level, sequences, genera, significant pairs) of one expansion summary."""
    with open(path, encoding="utf-8") as fh:
        x, xf = exp_view(json.load(fh))
    if not x or x.get("status") != "ok":
        return 0, 0, 0, ""
    lv = max(level(x), level(xf) if xf else 0)
    seqs = x.get("nseq") or x.get("unique") or 0
    pairs = (xf or {}).get("pairs") or x.get("pairs") or ""
    return lv, int(seqs), int(x.get("genera") or 0), str(pairs)


def pairs_of(before_dir, after_dir):
    """[(id, before view, after view)] for ids finished in both directories,
    plus the number finished only before."""
    out, only = [], 0
    if not os.path.isdir(before_dir):
        return out, only
    for f in sorted(os.listdir(before_dir)):
        if not f.endswith(".json"):
            continue
        b = os.path.join(before_dir, f)
        a = os.path.join(after_dir, f)
        if not os.path.exists(a):
            only += 1
            continue
        out.append((f[:-5], view(b), view(a)))
    return out, only


def report(title, rows, only, annot):
    print(f"\n## {title}: {len(rows)} paired, {only} not yet expanded again")
    if not rows:
        return
    m = [[0] * 4 for _ in range(4)]
    for _, b, a in rows:
        m[b[0]][a[0]] += 1
    print("level before \\ after   L0   L1   L2   L3")
    for i in range(4):
        print(f"L{i}                  " + "".join(f"{m[i][j]:5d}" for j in range(4)))
    for k, label in ((1, "sequences"), (2, "genera")):
        bs = [b[k] for _, b, _ in rows]
        as_ = [a[k] for _, _, a in rows]
        print(f"median {label}: {statistics.median(bs):g} before, {statistics.median(as_):g} after")
    up = [r for r in rows if r[1][0] < 3 <= r[2][0]]
    down = [r for r in rows if r[1][0] >= 3 > r[2][0]]
    for label, sel in (("reach L3 only in the dense run", up), ("lose L3 in the dense run", down)):
        print(f"{len(sel)} {label}")
        for key, b, a in sel:
            extra = annot.get(key) or {}
            note = "; ".join(f"{c}={extra[c]}" for c in ANNOT if extra.get(c))
            print(f"  {key}: L{b[0]} {b[1]} seqs {b[2]} genera -> L{a[0]} {a[1]} seqs "
                  f"{a[2]} genera; pairs {a[3][:120]}" + (f"; {note}" if note else ""))


def main():
    argv = sys.argv[1:]
    table = None
    if "--table" in argv:
        i = argv.index("--table")
        table = argv[i + 1]
        del argv[i:i + 2]
    if len(argv) < 3:
        raise SystemExit(__doc__)
    name, group, queries = argv[0], argv[1], argv[2:]
    annot = {}
    if table:
        with open(table, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                annot[os.path.basename(r["query"]).split("-")[0] + " " + r["segment"]] = r
    seg_rows, ctl_rows, seg_only, ctl_only = [], [], 0, 0
    for q in queries:
        qn = os.path.basename(q.rstrip("/")).split("-")[0]
        rows, only = pairs_of(os.path.join(q, "exp_" + group), os.path.join(q, "dense_" + name))
        seg_rows += [(f"{qn} {k}", b, a) for k, b, a in rows]
        seg_only += only
        rows, only = pairs_of(os.path.join(q, "cdsctl", name + "_sparse"),
                              os.path.join(q, "cdsctl", name + "_dense"))
        ctl_rows += [(f"{qn} {k}", b, a) for k, b, a in rows]
        ctl_only += only
    report("Segments, group run -> dense run", seg_rows, seg_only, annot)
    report("Coding-window controls, sparse -> dense gene families", ctl_rows, ctl_only, {})


if __name__ == "__main__":
    main()
