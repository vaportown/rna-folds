#!/usr/bin/env python3
"""Archaea wave 1: how far apart are the covarying columns of the CRISPR-array
segments? (2026-12-01)

Usage: archaea_crispr_periods.py <data/yield>

For each segment, the significant pairs of the last round's all-pairs test
(expand.py's summary JSON, "pairs") and of the CaCoFold run when it finished.
It fits the period (58.0 to 69.9 nt, step 0.1) that puts the most pairs within
3 columns of a whole number of periods, and counts them. A pair between the
same position of two repeat copies is spaced so; a hairpin's pairs are not.
"""
import glob
import json
import os
import sys
from collections import Counter

SEGS = [("y24", "q00980_2175005_2175858"), ("y27", "q00903_1678077_1679760"),
        ("y28", "q00368_831022_832390"), ("y28", "q00369_832689_834322"),
        ("y28", "q00370_837881_838780_f"), ("y28", "q00367_830155_830656_f")]


def parse(s):
    return [tuple(map(int, x.split(":")[0].split("-"))) for x in (s or "").split(",") if x]


def fit(pairs):
    best = (0.0, -1)
    for p10 in range(580, 700):
        p = p10 / 10
        n = sum(1 for i, j in pairs if j - i >= p - 3 and min((j - i) % p, p - (j - i) % p) <= 3)
        if n > best[1]:
            best = (p, n)
    return best


def main():
    root = sys.argv[1]
    for q, seg in SEGS:
        path = glob.glob(os.path.join(root, q + "-*", "exp_archaea", seg + ".json"))[0]
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        last = d["rounds"][-1]
        fold = d.get("fold") or {}
        print(f"{q} {seg}: round {last['round']}, {last['nseq']} sequences, {last['genera']} genera, "
              f"{last['phyla']} phyla; all-pairs: {last['sig_all']} significant pairs, {last['stacked']} stacked; "
              f"fold: {fold.get('status', 'not run')}, {fold.get('sig_bp', '')} significant base pairs, "
              f"{fold.get('helices_2bp', '')} helices with 2 or more")
        for name, pairs in (("all-pairs", parse(last.get("pairs"))), ("fold", parse(fold.get("pairs")))):
            if not pairs:
                continue
            p, n = fit(pairs)
            common = Counter(j - i for i, j in pairs).most_common(5)
            print(f"   {name}: period {p:.1f} nt fits {n} of {len(pairs)} ({100 * n / len(pairs):.0f}%); "
                  f"commonest spacings (columns, pairs): {common}")


if __name__ == "__main__":
    main()
