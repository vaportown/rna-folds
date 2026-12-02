#!/usr/bin/env python3
"""Does the sequence upstream of y01's core pair with atpE's own Shine-Dalgarno region?

Usage (ViennaRNA's python): y01_sd_pair.py <leaders prefix> <y01 hits tblout> [--n 30] [--seed 5]

Leaders (leaders.py <prefix>.fa/.tsv) are the intergenic region plus 30 nt of
the gene, in the gene's orientation, so the start codon is at len-30.
y01+ leaders have a hit in the tblout (cmsearch on the same FASTA, + strand).
Windows, per leader:
  SD window: the 25 nt before the start codon;
  upstream window: up to 60 nt before y01's conserved core, found as the first
    AG[CU]G[UC]GAGG in the leader (the core's 5' end, 2623455 in E. paludis);
    for leaders with no core, the 60 nt ending 80 nt before the start codon.
Statistic: the minimum free energy of the best duplex between the two windows
(RNA.duplexfold, kcal/mol; more negative pairs better), compared with
  swap: the same upstream window against the SD windows of up to --n leaders
        of other families (the composition of an SD region, without its
        co-evolution with this upstream window), and
  shuffle: the own SD window against --n dinucleotide shuffles of the
        upstream window.
Co-evolution predicts own < swap; chance pairing of a pyrimidine-rich stretch
with a purine-rich SD predicts own ~ swap. Genera are summarised first (mean
per genus), and the sign test is over genera, so dense genera count once.
"""
import csv
import math
import random
import re
import sys
from collections import defaultdict

import RNA


def read_fasta(path):
    out, name = {}, None
    for ln in open(path, encoding="ascii"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(ln.strip())
    return {k: "".join(v).upper().replace("T", "U") for k, v in out.items()}


def dishuffle(s, rng):
    """Dinucleotide-preserving shuffle (Altschul and Erickson 1985): random last
    edges out of every letter but the final one, redrawn until they form a tree
    into the final letter, then the other edges in random order before them."""
    if len(s) < 3:
        return s
    edges = defaultdict(list)
    for a, b in zip(s, s[1:]):
        edges[a].append(b)
    last = s[-1]
    verts = [v for v in edges if v != last]
    for _ in range(10000):
        lastedge = {v: rng.choice(edges[v]) for v in verts}
        ok = True
        for v in verts:
            u, seen = v, set()
            while u != last:
                if u in seen or u not in lastedge:
                    ok = False
                    break
                seen.add(u)
                u = lastedge[u]
            if not ok:
                break
        if ok:
            break
    else:
        raise RuntimeError("no Eulerian arrangement for " + s)
    lists = {}
    for v, outs in edges.items():
        o = list(outs)
        if v in lastedge:
            o.remove(lastedge[v])
            rng.shuffle(o)
            o.append(lastedge[v])
        else:
            rng.shuffle(o)
        lists[v] = o
    res, u = [s[0]], s[0]
    idx = defaultdict(int)
    for _ in range(len(s) - 1):
        nxt = lists[u][idx[u]]
        idx[u] += 1
        res.append(nxt)
        u = nxt
    return "".join(res)


def tax_of(t, rank):
    m = re.search(rank + r"__([^;]*)", t)
    return m.group(1) if m and m.group(1) else "?"


def sign_p(k, n):
    """Two-sided binomial sign-test p for k of n successes."""
    if n == 0:
        return 1.0
    tail = sum(math.comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def main():
    prefix, tbl = sys.argv[1], sys.argv[2]
    nn = int(sys.argv[sys.argv.index("--n") + 1]) if "--n" in sys.argv else 30
    seed = int(sys.argv[sys.argv.index("--seed") + 1]) if "--seed" in sys.argv else 5
    rng = random.Random(seed)
    seqs = read_fasta(prefix + ".fa")
    tax = {}
    for r in csv.DictReader(open(prefix + ".tsv", encoding="utf-8"), delimiter="\t"):
        tax[r["accession"]] = r["taxonomy"]
    plus = set()
    for ln in open(tbl, encoding="ascii"):
        if not ln.startswith("#") and ln.split()[9] == "+":
            plus.add(ln.split()[0])
    rec = []
    for name, s in seqs.items():
        acc = name.split("|")[0]
        st = len(s) - 30
        if st < 60 or s[st:st + 3] not in ("AUG", "GUG", "UUG"):
            continue
        sd = s[st - 25:st]
        m = re.search(r"AG[CU]G[UC]GAGG", s[:st])
        if name in plus and m:
            up = s[max(0, m.start() - 60):m.start()]
            grp = "y01+"
        elif name in plus:
            continue
        else:
            if st < 100:
                continue
            up = s[max(0, st - 140):st - 80]
            grp = "y01-"
        if len(up) < 15:
            continue
        t = tax.get(acc, "")
        rec.append({"name": name, "grp": grp, "up": up, "sd": sd, "fam": tax_of(t, "f"),
                    "gen": tax_of(t, "g"), "cls": tax_of(t, "c")})
    for r in rec:
        d = RNA.duplexfold(r["up"], r["sd"])
        r["own"] = d.energy
        r["own_struct"] = d.structure
    by_grp = defaultdict(list)
    for r in rec:
        by_grp[r["grp"]].append(r)
    for g in ("y01+", "y01-"):
        rs = by_grp[g]
        pool = rs
        for r in rs:
            others = [o for o in pool if o["fam"] != r["fam"]]
            pick = rng.sample(others, min(nn, len(others))) if others else []
            r["swap"] = sum(RNA.duplexfold(r["up"], o["sd"]).energy for o in pick) / len(pick) if pick else float("nan")
            r["shuf"] = sum(RNA.duplexfold(dishuffle(r["up"], rng), r["sd"]).energy for _ in range(nn)) / nn
        gen = defaultdict(list)
        for r in rs:
            gen[r["gen"]].append(r)
        gm = []
        for k, v in gen.items():
            own = sum(x["own"] for x in v) / len(v)
            sw = sum(x["swap"] for x in v) / len(v)
            sh = sum(x["shuf"] for x in v) / len(v)
            gm.append((k, own, sw, sh, len(v), v[0]["cls"]))
        k_sw = sum(1 for _, o, s, _, _, _ in gm if o < s)
        k_sh = sum(1 for _, o, _, s, _, _ in gm if o < s)
        n = len(gm)
        med = lambda xs: sorted(xs)[len(xs) // 2] if xs else float("nan")
        print(f"== {g}: {len(rs)} leaders, {n} genera")
        print(f"   median own {med([r['own'] for r in rs]):.1f}; swap {med([r['swap'] for r in rs]):.1f}; "
              f"shuffle {med([r['shuf'] for r in rs]):.1f} kcal/mol")
        print(f"   genera with own < swap: {k_sw}/{n} (sign p {sign_p(k_sw, n):.2g}); "
              f"own < shuffle: {k_sh}/{n} (sign p {sign_p(k_sh, n):.2g})")
        d_sw = [o - s for _, o, s, _, _, _ in gm]
        print(f"   mean per-genus own-swap {sum(d_sw) / n:.2f} kcal/mol")
        cls = defaultdict(list)
        for x in gm:
            cls[x[5]].append(x)
        for c, v in sorted(cls.items(), key=lambda kv: -len(kv[1])):
            ks = sum(1 for _, o, s, _, _, _ in v if o < s)
            print(f"   {c:<20} genera {len(v):>3}  own<swap {ks:>3}  mean own {sum(x[1] for x in v) / len(v):6.1f}"
                  f"  swap {sum(x[2] for x in v) / len(v):6.1f}  shuffle {sum(x[3] for x in v) / len(v):6.1f}")
    print("\nexamples (y01+), own duplex: upstream & SD")
    for r in by_grp["y01+"][:12]:
        print(f"  {r['gen'][:18]:<18} {r['own']:6.1f} {r['own_struct']:<40} {r['up'][-30:]} | {r['sd']}")


if __name__ == "__main__":
    main()
