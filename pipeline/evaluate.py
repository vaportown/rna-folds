#!/usr/bin/env python3
"""Score the pipeline on the recall genomes.

Usage: evaluate.py <recall root> <nar2024_motifs.tsv> <out prefix> [query dir names...]
                   [--fold-list FILE] [--sample N] [--exp NAME] [--ctl-exp NAME]

For each query dir with segments.tsv and aln/*.json this writes one row per
oriented segment (<prefix>.segments.tsv) with its R-scape evidence, the Rfam
control family it overlaps (rfam/<chrom>.ctl.tbl) and the 2024 paper motif
whose IGR it overlaps. It then prints recall for the controls and the paper's
motifs at three evidence levels, and how many segments overlap neither.

Evidence levels count significantly covarying pairs (E < 0.05, at least 4
columns apart) with each alignment column in at most one pair. In the all-pairs
test (aln/<id>.plain.json) a column keeps its most significant pair, taken
greedily by E-value. With a CaCoFold result (aln/<id>.json), only pairs in its
main nested structure count.
  L1: at least one such pair
  L2: at least two
  L3: at least three, with two in one helix (all-pairs test: two stacked,
      (i, j) and (i+1, j-1); CaCoFold: two in one helix of the structure,
      with loops of up to 2 nt)
A column that covaries with several partners is not a base pair. On
Thioalkalivibrio such clusters put 3 of 60 expanded coding-window controls at
L3 under an earlier rule that counted every significant pair. Under this rule
none of them reach L3, and every known RNA that did still does.

With --exp NAME, each segment also gets the result of its homolog expansion
(expand.py, <query dir>/<NAME>/<id>.json; both orientations of an IGR segment
share the expansion of one, since the all-pairs test does not depend on the
strand). Its level comes from the all-pairs test of the last round, and the
recall tables get a second block for the expanded segments. --ctl-exp NAME does
the same for the coding-window controls (<query dir>/cdsctl/<NAME>), and the
controls' levels from both stages are printed as false-positive rates.

With --fold-list FILE, the segments still needing CaCoFold are written there:
every segment overlapping a control or a paper motif, every segment with a
significant pair in the all-pairs test, and --sample N others chosen at random.
"""
import random
import csv
import json
import os
import sys
from collections import Counter, defaultdict

LEVELS = ("L1", "L2", "L3")


def sig_pairs(res):
    """(i, j, E-value, in the structure) for each pair in a result's 'pairs' field."""
    out = []
    for tok in (res.get("pairs") or "").split(","):
        if ":" not in tok:
            continue
        ij, e = tok.split(":", 1)
        i, j = ij.split("-")
        out.append((int(i), int(j), float(e.rstrip("*")), e.endswith("*")))
    return out


def ss_pairs(ss):
    """Pair table (1-based, both directions) of a WUSS structure's nested brackets."""
    stack, pt = {}, {}
    close = {">": "<", ")": "(", "]": "[", "}": "{"}
    for k, c in enumerate(ss or "", 1):
        if c in "<([{":
            stack.setdefault(c, []).append(k)
        elif c in close and stack.get(close[c]):
            i = stack[close[c]].pop()
            pt[i], pt[k] = k, i
    return pt


def helix_ids(pt):
    """A helix number for the opening position of every pair in a pair table.
    A helix is a run of stacked pairs with loops of up to 2 nt on either side."""
    hid, n = {}, 0
    for i in sorted(k for k, v in pt.items() if k < v):
        if i in hid:
            continue
        n += 1
        a, b = i, pt[i]
        hid[a] = n
        while True:
            nxt = next(((a + di, b - dj) for di in (1, 2, 3) for dj in (1, 2, 3)
                        if pt.get(a + di) == b - dj and a + di < b - dj), None)
            if nxt is None:
                break
            a, b = nxt
            hid[a] = n
    return hid


def level(res):
    """Evidence level of an R-scape result (see the module docstring)."""
    if not res or res.get("status") != "ok":
        return 0
    pairs = sig_pairs(res)
    if res.get("mode", "fold") == "fold":
        pt = ss_pairs(res.get("ss"))
        kept = [(i, j) for i, j, _, star in pairs if star and pt.get(i) == j]
        per = Counter(helix_ids(pt).get(i) for i, _ in kept)
        helix = bool(per) and max(per.values()) >= 2
    else:
        used, kept = set(), []
        for i, j, _, _ in sorted(pairs, key=lambda p: p[2]):
            if i not in used and j not in used:
                used.update((i, j))
                kept.append((i, j))
        have = set(kept)
        helix = sum(1 for i, j in kept if (i + 1, j - 1) in have or (i - 1, j + 1) in have) >= 2
    if len(kept) >= 3 and helix:
        return 3
    return min(len(kept), 2)


def load_result(qdir, seg):
    for suffix in (".json", ".plain.json"):
        p = os.path.join(qdir, "aln", seg + suffix)
        if os.path.exists(p):
            with open(p, encoding="utf-8") as fh:
                r = json.load(fh)
            r.setdefault("mode", "fold" if suffix == ".json" else "plain")
            if r.get("status", "").startswith("skipped") and suffix == ".json":
                continue
            return r
    return None


def base_id(seg):
    return seg[:-2] if seg.endswith(("_f", "_r")) else seg


def load_exp(qdir, name, seg):
    """Expansion summary for an oriented segment, from either orientation."""
    for cand in (seg, base_id(seg) + "_f", base_id(seg) + "_r", base_id(seg)):
        p = os.path.join(qdir, name, cand + ".json")
        if os.path.exists(p):
            with open(p, encoding="utf-8") as fh:
                return json.load(fh)
    return None


def exp_view(summary):
    """The last finished round of an expansion as a plain result, plus its fold."""
    if not summary:
        return None, None
    oks = [r for r in summary.get("rounds", []) if r.get("status") == "ok"]
    if not oks:
        return {"status": summary.get("status", "none")}, None
    last = dict(oks[-1], mode="plain")
    fold = summary.get("fold")
    return last, (dict(fold, mode="fold") if fold else None)


def powered(res):
    try:
        return res is not None and res.get("status") == "ok" and float(res.get("expected") or 0) >= 2
    except ValueError:
        return False


EXP_HEAD = ["exp_status", "exp_seqs", "exp_genera", "exp_phyla", "exp_avgid", "exp_sig",
            "exp_stacked", "exp_level", "exp_fold_sig_bp", "exp_fold_expected",
            "exp_fold_level", "exp_pairs", "exp_fold_ss"]


def exp_cols(s):
    x, xf = s.get("_x") or {}, s.get("_xf") or {}
    return [x.get("status", ""), x.get("unique", ""), x.get("genera", ""), x.get("phyla", ""),
            x.get("avgid", ""), x.get("sig_all", ""), x.get("stacked", ""),
            s["_xl"] if x else "", xf.get("sig_bp", ""), xf.get("expected", ""),
            s["_xfl"] if xf else "", x.get("pairs", ""), xf.get("ss", "")]


def add_exp(st, over):
    st[0] += 1
    st[1] += bool(over)
    tested = [s for s in over if s["_x"] and s["_x"].get("status") == "ok"]
    st[2] += bool(tested)
    best = max((s["_xl"] for s in tested), default=0)
    bestf = max((s["_xfl"] for s in tested), default=0)
    for i in range(3):
        st[3 + i] += best >= i + 1
        st[6 + i] += bestf >= i + 1


def overlap(a1, b1, a2, b2):
    return min(b1, b2) - max(a1, a2) + 1


def main():
    argv = sys.argv[1:]
    fold_list, sample, exp_name, ctl_exp = None, 100, None, None
    pos = []
    while argv:
        x = argv.pop(0)
        if x == "--fold-list":
            fold_list = argv.pop(0)
        elif x == "--sample":
            sample = int(argv.pop(0))
        elif x == "--exp":
            exp_name = argv.pop(0)
        elif x == "--ctl-exp":
            ctl_exp = argv.pop(0)
        else:
            pos.append(x)
    root, motifs_path, prefix = pos[:3]
    names = pos[3:] or sorted(d for d in os.listdir(root)
                              if os.path.exists(os.path.join(root, d, "segments.tsv")))
    need_fold = []
    with open(motifs_path, encoding="utf-8") as fh:
        motifs = list(csv.DictReader(fh, delimiter="\t"))
    seg_rows = []
    ctl_stats = defaultdict(lambda: [0] * 7)   # group -> n, found, tested, powered, L1-3
    mot_stats = defaultdict(lambda: [0] * 7)
    unknown = [0, 0, 0, 0, 0]  # segments, tested, L1, L2, L3
    # expanded: group -> n, found, expanded, L1-3 (all-pairs), L1-3 (CaCoFold structure)
    xctl = defaultdict(lambda: [0] * 9)
    xmot = defaultdict(lambda: [0] * 9)
    xunk = [0, 0, 0, 0, 0]
    negs = defaultdict(lambda: [0] * 4)        # control stage -> n, L1, L2, L3
    for name in names:
        qdir = os.path.join(root, name)
        with open(os.path.join(qdir, "chrom.txt"), encoding="utf-8") as fh:
            chrom = fh.read().strip()
        with open(os.path.join(root, "igr", chrom + ".igr.tsv"), encoding="utf-8") as fh:
            igrs = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        with open(os.path.join(qdir, "segments.tsv"), encoding="utf-8") as fh:
            segs = list(csv.DictReader(fh, delimiter="\t"))
        rfam_any = defaultdict(set)
        tblf = os.path.join(qdir, "rfam_full.tbl")
        if os.path.exists(tblf):
            for line in open(tblf, encoding="utf-8"):
                f = line.split()
                if line.startswith("#") or len(f) < 20 or f[19] == "=":
                    continue
                rfam_any[base_id(f[3])].add(f[1])   # one orientation is scanned
        ctx = {}
        ctxf = os.path.join(qdir, "context.tsv")
        if os.path.exists(ctxf):
            with open(ctxf, encoding="utf-8") as fh:
                ctx = {r["segment"]: r for r in csv.DictReader(fh, delimiter="\t")}
        for s in segs:
            s["_res"] = load_result(qdir, s["segment"])
            s["_lvl"] = level(s["_res"])
            xs = load_exp(qdir, exp_name, s["segment"]) if exp_name else None
            s["_x"], s["_xf"] = exp_view(xs)
            s["_xl"] = level(s["_x"]) if s["_x"] else 0
            s["_xfl"] = level(s["_xf"]) if s["_xf"] else 0
        for stage, adir, suffix in (("BLAST homologs, all-pairs", "aln", ".plain.json"),
                                    ("BLAST homologs, CaCoFold", "aln", ".json")):
            cdir = os.path.join(qdir, "cdsctl", adir)
            if not os.path.isdir(cdir):
                continue
            for f in os.listdir(cdir):
                if not f.endswith(suffix) or (suffix == ".json" and f.endswith(".plain.json")):
                    continue
                r = json.load(open(os.path.join(cdir, f), encoding="utf-8"))
                if r.get("status") != "ok":
                    continue
                r.setdefault("mode", "plain" if suffix == ".plain.json" else "fold")
                lv = level(r)
                st = negs[stage]
                st[0] += 1
                for i in range(3):
                    st[1 + i] += lv >= i + 1
        if ctl_exp and os.path.isdir(os.path.join(qdir, "cdsctl", ctl_exp)):
            cdir = os.path.join(qdir, "cdsctl", ctl_exp)
            for f in os.listdir(cdir):
                if not f.endswith(".json"):
                    continue
                x, xf = exp_view(json.load(open(os.path.join(cdir, f), encoding="utf-8")))
                if not x or x.get("status") != "ok":
                    continue
                for stage, r in (("expanded, all-pairs", x), ("expanded, CaCoFold", xf)):
                    if r is None:
                        if stage == "expanded, CaCoFold":
                            negs[stage][0] += 1   # not folded: no pair in the all-pairs test
                        continue
                    lv = level(r)
                    st = negs[stage]
                    st[0] += 1
                    for i in range(3):
                        st[1 + i] += lv >= i + 1
        # Rfam control hits in genome coordinates
        ctl = []
        tbl = os.path.join(root, "rfam", chrom + ".ctl.tbl")
        if os.path.exists(tbl):
            for line in open(tbl, encoding="utf-8"):
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 20 or f[19] == "=":
                    continue
                ig = igrs[f[3]]
                fs = int(ig["fstart"])
                a, b = sorted((int(f[9]), int(f[10])))
                ctl.append({"family": f[1], "start": fs + a - 1, "end": fs + b - 1,
                            "strand": f[11]})
        # paper motifs on this chromosome
        mots = []
        for m in motifs:
            if m["accession"] == chrom:
                a, b = sorted((int(m["start"]), int(m["end"])))
                mots.append({"id": f"{m['category']}-{m['genome']}-{m['num']}",
                             "cat": m["category"], "start": a, "end": b})
        unk_seen = {}
        for s in segs:
            a, b = int(s["start"]), int(s["end"])
            fam = [c["family"] for c in ctl if overlap(a, b, c["start"], c["end"]) >= 20]
            mot = [m["id"] for m in mots if overlap(a, b, m["start"], m["end"]) >= 20]
            s["_fam"], s["_mot"] = fam, mot
            s["_rfam"] = sorted(rfam_any.get(base_id(s["segment"]), ()))
            c = ctx.get(s["segment"], {})
            r = s["_res"] or {}
            seg_rows.append([name, s["segment"], s["strand"], s["igr_type"], s["start"], s["end"],
                             s["length"], s["species"], s["unique_seqs"], s["genera"],
                             s["genus"], s["family"], s["order"], s["class"], s["coding_like"],
                             r.get("status", ""), r.get("mode", ""), r.get("nseq", ""),
                             r.get("avgid", ""), r.get("sig_bp", ""), r.get("sig_all", ""),
                             r.get("stacked", ""), r.get("expected", ""), r.get("helices_2bp", ""),
                             r.get("min_helix_e", ""), s["_lvl"], ",".join(sorted(set(fam))),
                             ",".join(mot), ",".join(s["_rfam"]), c.get("q_distance", ""),
                             c.get("q_locus", ""), c.get("q_gene", ""), c.get("q_product", ""),
                             c.get("with_gene", ""), c.get("same_family", ""),
                             r.get("pairs", ""), r.get("ss", "")]
                            + exp_cols(s))
            if not fam and not mot and not s["_rfam"]:
                # one orientation per IGR segment (_f, or the only one): the best of
                # two would be a second test of the same sequences
                if not s["segment"].endswith("_r"):
                    unk_seen[base_id(s["segment"])] = [
                        bool(s["_res"] and s["_res"].get("status") == "ok"), s["_lvl"],
                        bool(s["_x"] and s["_x"].get("status") == "ok"), s["_xl"]]
        for tested, lv, xtested, xlv in unk_seen.values():
            unknown[0] += 1
            xunk[0] += 1
            unknown[1] += tested
            xunk[1] += xtested
            for i in range(3):
                unknown[2 + i] += lv >= i + 1
                xunk[2 + i] += xtested and xlv >= i + 1
        rest = []
        for s in segs:
            if os.path.exists(os.path.join(qdir, "aln", s["segment"] + ".json")):
                continue
            r = s["_res"]
            if r is None or r.get("status") != "ok":
                continue
            if s["_fam"] or s["_mot"] or int(r.get("sig_all") or 0) >= 1:
                need_fold.append((name, s["segment"]))
            else:
                rest.append((name, s["segment"]))
        random.Random(20261130).shuffle(rest)
        need_fold.extend(rest[:sample])
        for c in ctl:
            group = "tRNA" if c["family"] == "tRNA" else "other known"
            over = [s for s in segs if overlap(int(s["start"]), int(s["end"]),
                                              c["start"], c["end"]) >= 20]
            st = ctl_stats[group]
            st[0] += 1
            st[1] += bool(over)
            st[2] += any(s["_res"] and s["_res"].get("status") == "ok" for s in over)
            st[3] += any(powered(s["_res"]) for s in over)
            best = max((s["_lvl"] for s in over), default=0)
            for i in range(3):
                st[4 + i] += best >= i + 1
            add_exp(xctl[group], over)
        for m in mots:
            over = [s for s in segs if overlap(int(s["start"]), int(s["end"]),
                                              m["start"], m["end"]) >= 20]
            st = mot_stats[m["cat"]]
            st[0] += 1
            st[1] += bool(over)
            st[2] += any(s["_res"] and s["_res"].get("status") == "ok" for s in over)
            st[3] += any(powered(s["_res"]) for s in over)
            best = max((s["_lvl"] for s in over), default=0)
            for i in range(3):
                st[4 + i] += best >= i + 1
            add_exp(xmot[m["cat"]], over)
    head = ["query", "segment", "strand", "igr_type", "start", "end", "length", "species",
            "unique_seqs", "genera", "genus", "family", "order", "class", "coding_like",
            "status", "mode", "nseq", "avgid", "sig_bp", "sig_all", "stacked", "expected",
            "helices_2bp", "min_helix_e", "level", "rfam_control", "paper_motif", "rfam_any",
            "q_distance", "q_locus", "q_gene", "q_product", "with_gene", "same_family",
            "pairs", "ss"] + EXP_HEAD
    with open(prefix + ".segments.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(head) + "\n")
        for r in seg_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("queries:", ", ".join(names))
    print(f"{'set':14s} {'n':>5s} {'found':>6s} {'tested':>6s} {'powered':>7s} "
          f"{'L1':>5s} {'L2':>5s} {'L3':>5s}")
    for k in ("tRNA", "other known"):
        v = ctl_stats[k]
        print(f"{k:14s} {v[0]:5d} {v[1]:6d} {v[2]:6d} {v[3]:7d} {v[4]:5d} {v[5]:5d} {v[6]:5d}")
    for k in ("SRC", "WRC", "HRC", "MRC", "LRC", "MRSC", "PBC", "RLC", "sRNAC"):
        if k in mot_stats:
            v = mot_stats[k]
            print(f"paper {k:8s} {v[0]:5d} {v[1]:6d} {v[2]:6d} {v[3]:7d} {v[4]:5d} {v[5]:5d} "
                  f"{v[6]:5d}")
    print(f"{'neither':14s} {unknown[0]:5d} {'':6s} {unknown[1]:6d} {'':7s} {unknown[2]:5d} "
          f"{unknown[3]:5d} {unknown[4]:5d}")
    print("(neither = IGR segments, one orientation each, overlapping no control hit, "
          "no paper motif and no full-Rfam hit)")
    if exp_name:
        print(f"\nafter homolog expansion ({exp_name}): best level among overlapping segments")
        print(f"{'set':14s} {'n':>5s} {'found':>6s} {'expanded':>8s} {'L1':>5s} {'L2':>5s} "
              f"{'L3':>5s}   CaCoFold {'L1':>4s} {'L2':>4s} {'L3':>4s}")
        rows = [(k, xctl[k]) for k in ("tRNA", "other known")]
        rows += [(f"paper {k}", xmot[k]) for k in ("SRC", "WRC", "HRC", "MRC", "LRC", "MRSC",
                                                     "PBC", "RLC", "sRNAC") if k in xmot]
        for k, v in rows:
            print(f"{k:14s} {v[0]:5d} {v[1]:6d} {v[2]:8d} {v[3]:5d} {v[4]:5d} {v[5]:5d}   "
                  f"{'':8s} {v[6]:4d} {v[7]:4d} {v[8]:4d}")
        print(f"{'neither':14s} {xunk[0]:5d} {'':6s} {xunk[1]:8d} {xunk[2]:5d} {xunk[3]:5d} "
              f"{xunk[4]:5d}")
    if negs:
        print("\nnegative controls (coding windows): windows tested and how many reach each level")
        for k, v in negs.items():
            rate = lambda x: f"{x} ({100 * x / v[0]:.1f}%)" if v[0] else str(x)
            print(f"  {k:28s} n={v[0]:4d}  L1 {rate(v[1])}  L2 {rate(v[2])}  L3 {rate(v[3])}")
    if fold_list:
        with open(fold_list, "w", encoding="utf-8") as fh:
            for name, seg in need_fold:
                fh.write(f"{name}\t{seg}\n")
        print(f"{len(need_fold)} segments still need CaCoFold -> {fold_list}")


if __name__ == "__main__":
    main()
