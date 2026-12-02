#!/usr/bin/env python3
"""Apply the frozen rule and the consistency rule to held-out test results.

Usage: prereg_verdicts.py <results.tsv> [lead ...]

The input is prereg_test.py's results.tsv: every row, or the rows of the named
leads. For each row:
1. The frozen rule's verdict is recomputed from sig_frozen and expected, and
   must equal the row's verdict:
   - supported: at least 2 significant frozen pairs, 2 of them in one helix;
   - not supported: 3 or more pairs expected to covary, at most 1 significant;
   - untested: anything else.
2. The consistency rule drops every significant frozen pair that shares a
   column with another significant pair. It then applies the frozen rule to
   the pairs left.
The consistency rule was defined after the bacterial coding controls were seen
(LOG.md, 2026-11-30). prereg/archaea/README.md fixed it in advance for the
archaeal lead, which counts as supported only if both rules call it supported.

Prints a TSV with these columns: lead, label, held-out hits, expected,
significant frozen pairs, frozen verdict, pairs kept, consistency verdict, and
supported by both.
"""
import csv
import re
import sys


def rule(pairs, expected):
    per_helix = {}
    for _, _, h in pairs:
        per_helix[h] = per_helix.get(h, 0) + 1
    if len(pairs) >= 2 and max(per_helix.values()) >= 2:
        return "supported"
    if expected >= 3 and len(pairs) <= 1:
        return "not supported"
    return "untested"


def consistent(pairs):
    cols = {}
    for a, b, _ in pairs:
        for c in (a, b):
            cols[c] = cols.get(c, 0) + 1
    return [(a, b, h) for a, b, h in pairs if cols[a] == 1 and cols[b] == 1]


def main():
    path, leads = sys.argv[1], set(sys.argv[2:])
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["lead", "label", "hits", "expected", "sig_frozen", "frozen_rule", "kept",
                "consistency_rule", "supported_by_both"])
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if leads and r["lead"] not in leads:
                continue
            pairs = [(int(m.group(1)), int(m.group(2)), m.group(3))
                     for m in re.finditer(r"(\d+)-(\d+):[^()]+\(h(\d+)\)", r["sig_frozen"] or "")]
            exp_ = float(r["expected"] or 0)
            frozen = rule(pairs, exp_)
            if r["status"] == "ok" and frozen != r["verdict"]:
                sys.exit(f"{r['lead']} {r['label']}: recomputed {frozen!r}, row says {r['verdict']!r}")
            if r["status"] != "ok":
                frozen = r["verdict"]
            kept = consistent(pairs)
            cons = rule(kept, exp_) if r["status"] == "ok" else frozen
            w.writerow([r["lead"], r["label"], r["hits"], r["expected"], r["sig_frozen"], frozen,
                        ",".join(f"{a}-{b}(h{h})" for a, b, h in kept), cons,
                        "yes" if frozen == cons == "supported" else "no"])


if __name__ == "__main__":
    main()
