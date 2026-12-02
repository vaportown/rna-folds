#!/usr/bin/env python3
"""y14's helix 3 sequence by sequence: which pairs does each held-out row make?

Usage: helix3_fold.py <test.sto> <first col> <last col> [i-j ...]   (1-based columns)

<test.sto> is align_effect.py's <tag>.test.sto (held-out rows only, query row
dropped). For each row:
  - each column pair i-j given is scored as Watson-Crick or G-U, other, or gap;
  - the residues of columns first..last, ungapped, are folded alone (RNAfold
    --noPS, MFE), and the result is read as the alignment's own pairs: a fold
    pair between the residues in columns a and b counts as a-b.
Prints, per given pair, the rows that pair it canonically; the column pairs the
rows' own folds make most often; and the commonest folds as dot-brackets over
the columns (gaps shown as '-').
"""
import collections
import os
import subprocess
import sys

RNAFOLD = os.path.join(os.environ.get("RNA_FOLDS_TOOLS", ""), "RNAfold")
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}


def read_rows(path):
    rows = {}
    for ln in open(path, encoding="ascii"):
        if not ln.strip() or ln.startswith("#") or ln.startswith("//"):
            continue
        name, seq = ln.split()
        rows[name] = rows.get(name, "") + seq.upper().replace("T", "U").replace(".", "-")
    return rows


def main():
    sto, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    given = [tuple(int(x) for x in a.split("-")) for a in sys.argv[4:]]
    rows = read_rows(sto)
    n = len(rows)
    print(f"{sto}: {n} rows; folding columns {first}-{last} of each alone")
    for i, j in given:
        c = collections.Counter()
        for s in rows.values():
            a, b = s[i - 1], s[j - 1]
            c["gap" if "-" in (a, b) else "canonical" if a + b in CANON else "other"] += 1
        top = collections.Counter(s[i - 1] + s[j - 1] for s in rows.values()).most_common(4)
        print(f"   {i}-{j}: canonical {c['canonical']} ({c['canonical'] / n:.0%}), other {c['other']}, "
              f"gap {c['gap']}; commonest {', '.join(f'{k} {v}' for k, v in top)}")
    names = list(rows)
    cols, seqs = {}, []
    for nm in names:
        s = rows[nm]
        cs = [k + 1 for k in range(first - 1, last) if s[k] != "-"]
        cols[nm] = cs
        seqs.append(f">{nm}\n{''.join(s[k - 1] for k in cs)}\n")
    out = subprocess.run([RNAFOLD, "--noPS"], input="".join(seqs), capture_output=True, text=True,
                         check=True).stdout.splitlines()
    folds, k = {}, 0
    while k < len(out):
        if out[k].startswith(">"):
            folds[out[k][1:].split()[0]] = out[k + 2].split()[0]
            k += 3
        else:
            k += 1
    pair_count, pattern = collections.Counter(), collections.Counter()
    for nm in names:
        ss, cs = folds[nm], cols[nm]
        stack, view = [], {c: "-" for c in range(first, last + 1)}
        for c in cs:
            view[c] = "."
        for p, ch in enumerate(ss):
            if ch == "(":
                stack.append(p)
            elif ch == ")":
                q = stack.pop()
                pair_count[(cs[q], cs[p])] += 1
                view[cs[q]], view[cs[p]] = "(", ")"
        pattern["".join(view[c] for c in range(first, last + 1))] += 1
    print(f"   column pairs the rows' own folds make (rows of {n}):")
    print("     " + "  ".join(f"{i}-{j}:{v}" for (i, j), v in sorted(pair_count.items(), key=lambda x: -x[1])
                              if v >= n * 0.05))
    print(f"   commonest folds over columns {first}-{last}:")
    for pat, v in pattern.most_common(8):
        print(f"     {pat}  {v}")


if __name__ == "__main__":
    main()
