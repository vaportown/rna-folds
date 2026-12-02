#!/usr/bin/env python3
"""Apply the frozen verdict rule with and without the post hoc column rule.

Usage: posthoc_columns.py <results.tsv> [<results.tsv> ...]

Reads the held-out tests' results tables (pipeline/heldout_test.py's format:
sig_frozen lists the significant frozen pairs as i-j:E(hN), expected is
R-scape's predicted number of covarying frozen pairs).

The frozen rule (prereg/README.md): supported if at least 2 significant frozen
pairs sit in one frozen helix; not supported if R-scape expects 3 or more and at
most 1 is significant; otherwise untested.

The post hoc rule (LOG.md, 2026-11-30 night, defined after the Terriglobia
coding controls): first drop every significant pair that shares a column with
another significant pair, since a column in a real helix pairs only once; then
apply the frozen rule to what is left.

Prints one line per test: the frozen verdict as recorded, the frozen verdict
recomputed, the pairs the post hoc rule drops, and the post hoc verdict.
"""
import collections
import sys


def verdict(pairs, expected):
    per_helix = collections.Counter(h for _, _, h in pairs)
    if per_helix and max(per_helix.values()) >= 2:
        return "supported"
    if expected is not None and expected >= 3 and len(pairs) <= 1:
        return "not supported"
    return "untested"


def main():
    for path in sys.argv[1:]:
        rows = open(path, encoding="ascii").read().splitlines()
        head = rows[0].split("\t")
        for row in rows[1:]:
            r = dict(zip(head, row.split("\t")))
            pairs = []
            for item in filter(None, r.get("sig_frozen", "").split(",")):
                cols, rest = item.split(":", 1)
                i, j = (int(x) for x in cols.split("-"))
                pairs.append((i, j, rest[rest.index("(") + 1:-1]))
            expected = float(r["expected"]) if r.get("expected") else None
            uses = collections.Counter(c for i, j, _ in pairs for c in (i, j))
            kept = [p for p in pairs if uses[p[0]] == 1 and uses[p[1]] == 1]
            dropped = [f"{i}-{j}" for i, j, _ in pairs if (i, j, _) not in kept]
            frozen = verdict(pairs, expected)
            print(f"{r['lead']}\t{r['label']}\trecorded={r['verdict']}\tfrozen={frozen}\t"
                  f"significant={len(pairs)}\tdistinct_columns={len(uses)}\t"
                  f"dropped={','.join(dropped) or 'none'}\tposthoc={verdict(kept, expected)}")


if __name__ == "__main__":
    main()
