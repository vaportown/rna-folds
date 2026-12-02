#!/usr/bin/env python3
"""Is there a hairpin at a fixed place just upstream of y14, more than chance gives?

Usage: upstream_hairpin.py <hits.fa> <leaders.fa> <out dir> [--up 70] [--shuffles 3]
                           [--anchor <round alignment, r<N>.full.sto>]

<hits.fa> holds a refine.py round's hits, named <leader>/<from>-<to> with
positions in the leader (from > to: the leader's minus strand); <leaders.fa>
holds the leaders those names point to.

For each hit, up to --up nt of its leader just before the hit's first base is
folded alone (RNAfold, MFE). With --anchor, the window ends instead just before
the hit's residue in the alignment's first paired column (the first bracket of
SS_cons; the next residue when the hit has a gap there), so it is measured from
the outermost pair of the model rather than from where the hit happens to start. Its hairpins are read from the structure: a
hairpin is the run of nested pairs around one loop, widened outward until a
pair encloses a second branch. The hairpin nearest the hit (the 3'-most one)
gives its base pairs, its G-C pairs, the gap from its last paired base to the
hit's first base, and its own free energy (RNAeval of that stretch alone).
The null is the same for each upstream sequence shuffled with its dinucleotides
kept (esl-shuffle -d, --shuffles per sequence, seed 42).

Prints, for the hits and for the shuffles: how many have a hairpin of at least
6 bp nearest the hit, its gap, pairs and energy, and the share whose nearest
hairpin has at least 6 bp and ends 10-30 nt before the hit.

Writes <out>/upstream.fa (named as the hits) and <out>/hairpins.tsv (one row
per hit: name, upstream length, structure, hairpin from, to, pairs, G-C pairs,
gap, energy).
"""
import os
import random
import re
import statistics
import subprocess
import sys

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
COMP = str.maketrans("ACGUTN", "UGCAAN")


def read_fa(path):
    recs, name = {}, None
    for ln in open(path, encoding="ascii"):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            recs[name] = []
        elif name:
            recs[name].append(ln.strip())
    return {k: "".join(v).upper().replace("T", "U") for k, v in recs.items()}


def fold_many(seqs):
    """RNAfold each (name, seq); returns {name: structure}."""
    inp = "".join(f">{n}\n{s}\n" for n, s in seqs)
    out = subprocess.run([os.path.join(ENV, "RNAfold"), "--noPS"], input=inp, capture_output=True, text=True,
                         check=True).stdout.splitlines()
    res, k = {}, 0
    while k < len(out):
        if out[k].startswith(">"):
            res[out[k][1:].split()[0]] = out[k + 2].split()[0]
            k += 3
        else:
            k += 1
    return res


def energies(items):
    """RNAeval free energy of each (sequence, structure)."""
    if not items:
        return []
    inp = "".join(f"{s}\n{t}\n" for s, t in items)
    out = subprocess.run([os.path.join(ENV, "RNAeval")], input=inp, capture_output=True, text=True,
                         check=True).stdout.splitlines()
    return [float(re.search(r"\(\s*(-?[0-9.]+)\)\s*$", ln).group(1)) for ln in out if re.search(r"\(\s*-?[0-9.]+\)\s*$", ln)]


def pairs_of(ss):
    stack, pair = [], {}
    for k, c in enumerate(ss):
        if c == "(":
            stack.append(k)
        elif c == ")":
            i = stack.pop()
            pair[i], pair[k] = k, i
    return pair


def hairpins(ss):
    """Hairpins of a dot-bracket structure, as (from, to, pairs), 0-based: from the
    pair closing each hairpin loop, step outward past unpaired bases on both sides
    while the next paired bases pair with each other (bulges and interior loops
    stay in the hairpin; a multiloop or the outside ends it)."""
    pair = pairs_of(ss)
    out = []
    for i in sorted(pair):
        j = pair[i]
        if j < i or any(ss[x] != "." for x in range(i + 1, j)):
            continue
        a, b = i, j
        while True:
            p, q = a - 1, b + 1
            while p >= 0 and ss[p] == ".":
                p -= 1
            while q < len(ss) and ss[q] == ".":
                q += 1
            if p >= 0 and q < len(ss) and ss[p] == "(" and pair.get(p) == q:
                a, b = p, q
            else:
                break
        out.append((a, b, sum(1 for x in range(a, b + 1) if ss[x] == "(")))
    return out


def nearest(seq, ss):
    """The 3'-most hairpin: (from, to, pairs, G-C pairs, gap to the sequence's end)."""
    hp = hairpins(ss)
    if not hp:
        return None
    pair = pairs_of(ss)
    a, b, n = max(hp, key=lambda h: h[1])
    gc = sum(1 for x in range(a, b + 1) if ss[x] == "(" and {seq[x], seq[pair[x]]} == {"G", "C"})
    return a, b, n, gc, len(seq) - 1 - b


def summarise(label, rows):
    have = [r for r in rows if r and r[2] >= 6]
    near = [r for r in have if 10 <= r[4] <= 30]
    print(f"{label}: {len(rows)} sequences; nearest hairpin has >= 6 bp in {len(have)} ({len(have) / len(rows):.0%}); "
          f"of those ending 10-30 nt before the hit: {len(near)} ({len(near) / len(rows):.0%} of all)")
    if have:
        gaps = sorted(r[4] for r in have)
        print(f"   gap to the hit, median {statistics.median(gaps)}, quartiles {gaps[len(gaps) // 4]}-"
              f"{gaps[3 * len(gaps) // 4]}; pairs median {statistics.median(r[2] for r in have)}; G-C pairs median "
              f"{statistics.median(r[3] for r in have)}; energy median {statistics.median(r[5] for r in have):.1f}")
        hist = {}
        for g in gaps:
            hist[min(g // 5 * 5, 60)] = hist.get(min(g // 5 * 5, 60), 0) + 1
        print("   gaps in 5-nt bins: " + "  ".join(f"{k}-{k + 4 if k < 60 else '+'}:{v}" for k, v in sorted(hist.items())))


def main():
    args = sys.argv[1:]
    up, nshuf = 70, 3
    sto = None
    for flag in ("--up", "--shuffles", "--anchor"):
        if flag in args:
            i = args.index(flag)
            if flag == "--up":
                up = int(args[i + 1])
            elif flag == "--shuffles":
                nshuf = int(args[i + 1])
            else:
                sto = args[i + 1]
            del args[i:i + 2]
    shift = {}
    if sto:
        sys.path.insert(0, os.path.join(os.environ.get("RNA_FOLDS_ROOT", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), "pipeline"))
        import prereg
        order, aseqs, gc = prereg.read_sto(sto)
        c0 = min(k for k, c in enumerate(gc["SS_cons"]) if c in "<([{")
        shift = {n: sum(1 for c in aseqs[n][:c0] if c.isalpha()) for n in order}
        print(f"anchor: alignment column {c0 + 1}, the first paired one; residues before it per hit, median "
              f"{statistics.median(shift.values())}")
    hits_fa, leaders_fa, out = args
    os.makedirs(out, exist_ok=True)
    leaders = read_fa(leaders_fa)
    ups = []
    for name in read_fa(hits_fa):
        lid, rng = name.rsplit("/", 1)
        f, t = (int(x) for x in rng.split("-"))
        lead = leaders[lid]
        if sto:
            if name not in shift:
                continue
            f = f + shift[name] if f <= t else f - shift[name]
        if f <= t:
            s = lead[max(0, f - 1 - up):f - 1]
        else:
            rc = lead.translate(COMP)[::-1]
            f2 = len(lead) - f + 1
            s = rc[max(0, f2 - 1 - up):f2 - 1]
        if len(s) >= 25:
            ups.append((name, s))
    fa = os.path.join(out, "upstream.fa")
    with open(fa, "w", encoding="ascii") as fh:
        for n, s in ups:
            fh.write(f">{n}\n{s}\n")
    print(f"{len(ups)} hits with at least 25 nt of leader before them (up to {up} used); "
          f"length median {statistics.median(len(s) for _, s in ups)}")
    shuf = subprocess.run([os.path.join(ENV, "esl-shuffle"), "-d", "-N", str(nshuf), "--seed", "42", fa],
                          capture_output=True, text=True, check=True).stdout
    sh, name = [], None
    for ln in shuf.splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0] + f"#{len(sh)}"
            sh.append([name, ""])
        else:
            sh[-1][1] += ln.strip().upper().replace("T", "U")
    for label, recs, write in (("hits", ups, True), ("shuffles", [tuple(x) for x in sh], False)):
        ss = fold_many(recs)
        rows, ev = [], []
        for n, s in recs:
            r = nearest(s, ss[n])
            rows.append(r)
            if r:
                a, b = r[0], r[1]
                ev.append((s[a:b + 1], ss[n][a:b + 1]))
        es = iter(energies(ev))
        rows = [r + (next(es),) if r else None for r in rows]
        if write:
            with open(os.path.join(out, "hairpins.tsv"), "w", encoding="ascii") as fh:
                fh.write("name\tlength\tstructure\tfrom\tto\tpairs\tgc_pairs\tgap\tenergy\n")
                for (n, s), r in zip(recs, rows):
                    cells = [str(x) for x in r] if r else [""] * 6
                    fh.write(f"{n}\t{len(s)}\t{ss[n]}\t" + "\t".join(cells) + "\n")
        summarise(label, rows)


if __name__ == "__main__":
    main()
