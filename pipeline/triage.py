#!/usr/bin/env python3
"""Second-look checks on expanded segments: a coding signal, guide-RNA boxes,
and the genes the query's own segment lies next to.

Usage: triage.py <query dir> <NAME> <out.tsv> [--annot ANNOT_DIR] [--budget SECONDS]
                 [segment ids...]

The segments are those named, or else every expanded segment at L3
(evaluate.py's rule, in the all-pairs test or in the CaCoFold structure). Rows
already in <out.tsv> are kept, so a run after a new wave checks only the new
segments. For each, the last finished round's alignment is read: the CaCoFold
alignment <NAME>/<id>/fold/r<k>.cacofold.sto when there is one, else r<k>.sto.

- RNAcode 0.3.1 (Washietl et al. 2011) runs on the query's row and up to 15
  others spread over identity to it (0.5 to 0.97, rows covering 70% of the
  query), columns where the query has a gap left out. rnacode_p is the best
  p-value (100 samples) and rnacode_frame its strand and frame relative to the
  query. RNAcode's own cut, p < 0.05, is too loose for these alignments. In
  six genomes (recall 34, 45 and 65; yield y07, y14 and y28), 14 of the 52
  known RNAs at L3 scored below 0.05, and a SAM riboswitch of Caldilinea
  (q00996) scored 4.2e-4, its best segment inside the aptamer (p-values are
  sampled: 9.2e-4 in a second run). All 28 segments below 1e-4 were below L3,
  and 23 of them overlap a CDS of the NCBI annotation that Prodigal missed or
  cut short: small ribosomal protein genes, transposase genes, prfB with its
  programmed frameshift, the selenoprotein SelD. CODING_P = 1e-4 is the cut
  for the coding flag.
- H/ACA: archaeal and eukaryotic H/ACA guide RNAs are hairpins each followed by
  an ACA (or the H box, ANANNA) a few nucleotides past the hairpin's 3' strand.
  haca_boxes counts the helices of the CaCoFold structure whose outermost pair
  is followed, in the next column or the one after, by unpaired A-N-A columns
  with both A's in at least 90% of rows; it is empty when the alignment has no
  CaCoFold structure. Methanoculleus segment q00248 (yield run, archaea), a
  homolog of the Haloferax volcanii guide RNA sR-h45 (LOG.md), has two, at 149
  and 146 of 150 rows. In bacteria, which have no such guides, boxes mean
  little: 11 of the 46 known RNAs at L3 in five bacterial genomes have one,
  and Coraliomargarita's RNase P RNA has two.
- C/D: box C (RUGAUGA) near a C/D guide's 5' end and box D (CUGA) near its 3'
  end. cd_boxes is "C" and/or "D" when the query has UGAUGA in its first 30 nt
  or CUGA in its last 20 nt, and that box's columns hold the same bases in at
  least 80% of rows.
- Neighbours, from the query genome's per-contig annotation tables
  (<ANNOT_DIR>/<accession>/<contig>.genes.tsv, written by yield_stage1.sh, or
  <ANNOT_DIR>/<contig>.genes.tsv in the recall layout; default
  <query dir>/../annot): the distance from the query segment to the
  nearest rRNA gene and to the nearest tRNA or tmRNA gene (0 when they
  overlap), and the nearest CDS whose product names a transposase, integrase,
  recombinase, resolvase, TnpB or an IS element, with its product. Pre-rRNA
  leader and trailer helices and attachment sites lie next to such genes.
  cds_overlap is the largest overlap in nt between the segment and an
  annotated CDS (the IGRs come from Prodigal's genes, not NCBI's), with that
  CDS's product.

Writes one row per segment to <out.tsv>, the table rewritten after each. With
--budget, no segment starts unless one as long as the longest so far would end
within that many seconds. The exit status is 3 while segments are left, or when
another run holds the lock on <out.tsv>.lock, and 0 when all are done.
"""
import csv
import fcntl
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import exp_view, level  # noqa: E402

RNACODE = os.environ.get("RNA_FOLDS_RNACODE", "RNAcode")
CODING_P = 1e-4  # see the docstring
MOBILE = re.compile(r"transposase|integrase|recombinase|resolvase|tnpb|\bis\d|insertion sequence", re.I)
HEAD = ["segment", "contig", "start", "end", "rows", "rnacode_p", "rnacode_frame", "haca_boxes",
        "cd_boxes", "rrna_dist", "rrna", "trna_dist", "mobile_dist", "mobile_product", "cds_overlap",
        "cds_product"]
OPEN, CLOSE = "<({", ">)}"


def read_sto(path):
    seqs, order, ss = {}, [], ""
    with open(path, encoding="ascii") as fh:
        for line in fh:
            if line.startswith("#=GC "):
                f = line.split()
                # CaCoFold writes extra layers (pseudoknots, triplets) as SS_cons_1, ...
                if len(f) == 3 and f[1] == "SS_cons":
                    ss += f[2]
            elif line.strip() and not line.startswith("#") and not line.startswith("//"):
                n, s = line.split()
                if n not in seqs:
                    order.append(n)
                    seqs[n] = ""
                seqs[n] += s
    return seqs, order, ss


def pairs_of(ss):
    stacks, pt = {o: [] for o in OPEN}, {}
    for i, c in enumerate(ss):
        if c in OPEN:
            stacks[c].append(i)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            if stacks[o]:
                j = stacks[o].pop()
                pt[i], pt[j] = j, i
    return pt


def haca_boxes(seqs, order, ss):
    """helices whose 3' strand is followed by unpaired, conserved A-N-A"""
    pt = pairs_of(ss)
    n = 0
    for j in sorted(pt):
        i = pt[j]
        if i > j:
            continue
        # j closes a helix's outermost pair when j+1 does not continue the stack
        if (j + 1) in pt and pt[j + 1] == i - 1:
            continue
        for k in range(j + 1, j + 3):
            if k + 2 >= len(ss) or any(x in pt for x in (k, k + 1, k + 2)):
                continue
            fa = Counter(seqs[r][k].upper() for r in order)["A"] / len(order)
            fb = Counter(seqs[r][k + 2].upper() for r in order)["A"] / len(order)
            if fa >= 0.9 and fb >= 0.9:
                n += 1
                break
    return n


def cd_boxes(seqs, order, q):
    s = seqs[q]
    cols = [i for i, c in enumerate(s) if c not in "-."]
    qs = "".join(s[i] for i in cols).upper().replace("T", "U")
    out = ""
    for box, motif, lo, hi in (("C", "UGAUGA", 0, 30), ("D", "CUGA", len(qs) - 20, len(qs))):
        at = qs.find(motif, max(lo, 0))
        if at < 0 or at + len(motif) > hi:
            continue
        cc = cols[at:at + len(motif)]
        keep = sum(all(seqs[r][c].upper().replace("T", "U") == qs[at + x] for x, c in enumerate(cc))
                   for r in order)
        if keep / len(order) >= 0.8:
            out += box
    return out


def identity(a, b):
    m = n = 0
    for x, y in zip(a, b):
        if x in "-." or y in "-.":
            continue
        n += 1
        m += x.upper() == y.upper()
    return m / n if n else 0.0


def clean(s):
    s = s.upper().replace(".", "-").replace("U", "T")
    return "".join(c if c in "ACGT-" else "N" for c in s)


def rnacode(seqs, order, q, tmp):
    keep = [i for i, c in enumerate(seqs[q]) if c not in "-."]
    rows = {n: clean("".join(seqs[n][i] for i in keep)) for n in order}
    cand = []
    for n in order:
        if n == q:
            continue
        cov = sum(c != "-" for c in rows[n]) / len(rows[q])
        idv = identity(rows[q], rows[n])
        if cov >= 0.7 and 0.5 <= idv <= 0.97:
            cand.append((idv, n))
    cand.sort()
    pick = []
    if cand:
        k = min(15, len(cand))
        pick = list(dict.fromkeys(cand[round(x * (len(cand) - 1) / max(k - 1, 1))][1] for x in range(k)))
    if not pick:
        return 1, "", ""
    names = [q] + pick
    aln = os.path.join(tmp, "a.aln")
    with open(aln, "w", encoding="ascii") as fh:
        fh.write("CLUSTAL W(1.83) multiple sequence alignment\n\n")
        for s in range(0, len(keep), 60):
            for x, n in enumerate(names):
                fh.write(f"s{x:02d}        {rows[n][s:s + 60]}\n")
            fh.write("\n")
    try:
        p = subprocess.run([RNACODE, "--tabular", "--best-only", aln], capture_output=True,
                           text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return len(names), "timeout", ""
    if p.returncode != 0:
        return len(names), "error", ""
    best = None
    for line in p.stdout.splitlines():
        f = line.split()
        if len(f) >= 11 and f[6] == "s00":
            pv = float(f[10])
            if best is None or pv < best[0]:
                best = (pv, f"{f[1]}{f[2]}")
    if best is None:
        return len(names), "1", ""
    return len(names), f"{best[0]:.3g}", best[1]


def neighbours(annot_dir, acc, contig, a, b):
    out = {"rrna_dist": "", "rrna": "", "trna_dist": "", "mobile_dist": "", "mobile_product": "",
           "cds_overlap": "", "cds_product": ""}
    path = next((x for x in (os.path.join(annot_dir, acc, contig + ".genes.tsv"),
                             os.path.join(annot_dir, contig + ".genes.tsv")) if os.path.exists(x)), None)
    if path is None:
        return out
    best = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s, e = int(r["start"]), int(r["end"])
            d = max(0, s - b, a - e)
            kind = r["kind"]
            if kind == "CDS":
                o = min(b, e) - max(a, s) + 1
                if o > 0 and ("cds" not in best or o > best["cds"][0]):
                    best["cds"] = (o, r.get("product") or "")
            if kind == "rRNA":
                key, label = "rrna", (r.get("product") or "rRNA")
            elif kind in ("tRNA", "tmRNA"):
                key, label = "trna", kind
            elif kind == "CDS" and MOBILE.search(r.get("product") or ""):
                key, label = "mobile", r["product"]
            else:
                continue
            if key not in best or d < best[key][0]:
                best[key] = (d, label)
    if "rrna" in best:
        out["rrna_dist"], out["rrna"] = str(best["rrna"][0]), best["rrna"][1]
    if "trna" in best:
        out["trna_dist"] = str(best["trna"][0])
    if "mobile" in best:
        out["mobile_dist"], out["mobile_product"] = str(best["mobile"][0]), best["mobile"][1]
    if "cds" in best:
        out["cds_overlap"], out["cds_product"] = str(best["cds"][0]), best["cds"][1]
    return out


HIT = re.compile(r"^(?P<acc>[^|]+)\|(?P<contig>[^|]+)\|(?P<A>\d+)-(?P<B>\d+)/(?P<f>\d+)-(?P<t>\d+)$")


def query_row(order, acc, contig, a, b):
    """the query genome's row that overlaps the segment most (names as in
    exp_context.py: <accession>|<contig>|<A>-<B>/<from>-<to>); else its first row"""
    best, first = None, None
    for n in order:
        m = HIT.match(n)
        if not m or m["acc"] != acc:
            continue
        first = first or n
        if m["contig"] != contig:
            continue
        a0 = int(m["A"])
        s, e = sorted((a0 + int(m["f"]) - 1, a0 + int(m["t"]) - 1))
        o = min(e, b) - max(s, a) + 1
        if o > 0 and (best is None or o > best[0]):
            best = (o, n)
    return best[1] if best else first


def alignment_of(qdir, name, seg):
    with open(os.path.join(qdir, name, seg + ".json"), encoding="utf-8") as fh:
        summary = json.load(fh)
    oks = [r for r in summary.get("rounds", []) if r.get("status") == "ok"]
    if not oks:
        return None
    k = oks[-1]["round"]
    for p in (os.path.join(qdir, name, seg, "fold", f"r{k}.cacofold.sto"),
              os.path.join(qdir, name, seg, f"r{k}.sto")):
        if os.path.exists(p):
            return p
    return None


def best_level(qdir, name, seg):
    with open(os.path.join(qdir, name, seg + ".json"), encoding="utf-8") as fh:
        x, xf = exp_view(json.load(fh))
    if not x or x.get("status") != "ok":
        return 0
    return max(level(x), level(xf) if xf else 0)


def check(qdir, name, seg, acc, where, annot_dir, tmp):
    contig, a, b = where
    row = {"segment": seg, "contig": contig, "start": a, "end": b, "rows": "", "rnacode_p": "",
           "rnacode_frame": "", "haca_boxes": "", "cd_boxes": ""}
    sto = alignment_of(qdir, name, seg)
    if sto:
        seqs, order, ss = read_sto(sto)
        q = query_row(order, acc, contig, a, b)
        if q is not None:
            row["rows"], row["rnacode_p"], row["rnacode_frame"] = rnacode(seqs, order, q, tmp)
            folded = sto.endswith(".cacofold.sto") and len(ss) == len(seqs[q])
            row["haca_boxes"] = haca_boxes(seqs, order, ss) if folded else ""
            row["cd_boxes"] = cd_boxes(seqs, order, q)
    row.update(neighbours(annot_dir, acc, contig, a, b))
    return row


def write(out, done):
    with open(out + ".part", "w", encoding="utf-8") as fh:
        fh.write("\t".join(HEAD) + "\n")
        for seg in sorted(done):
            fh.write("\t".join(str(done[seg].get(k, "")) for k in HEAD) + "\n")
    os.replace(out + ".part", out)


def coding(p):
    try:
        return float(p) < CODING_P
    except ValueError:
        return False


def main():
    argv = sys.argv[1:]
    opts = {"--annot": None, "--budget": "0"}
    for opt in opts:
        if opt in argv:
            k = argv.index(opt)
            opts[opt] = argv[k + 1]
            del argv[k:k + 2]
    budget = float(opts["--budget"])
    t0 = time.time()
    qdir, name, out = argv[:3]
    named = argv[3:]
    annot_dir = opts["--annot"] or os.path.join(os.path.dirname(os.path.abspath(qdir)), "annot")
    with open(os.path.join(qdir, "chrom.txt"), encoding="utf-8") as fh:
        acc = fh.read().strip()
    # one run per table at a time; the kernel drops the lock when its holder exits
    lock = open(out + ".lock", "w", encoding="ascii")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f"{qdir}: another triage into {out} is running", file=sys.stderr)
        sys.exit(3)
    done = {}
    if os.path.exists(out):
        with open(out, encoding="utf-8") as fh:
            done = {r["segment"]: r for r in csv.DictReader(fh, delimiter="\t") if r.get("segment")}
    where = {}
    with open(os.path.join(qdir, "segments.tsv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            where[r["segment"]] = (r["contig"], int(r["start"]), int(r["end"]))
    edir = os.path.join(qdir, name)
    segs = named or sorted(f[:-5] for f in os.listdir(edir) if f.endswith(".json"))
    todo = [s for s in segs if s not in done and s in where and os.path.exists(os.path.join(edir, s + ".json"))
            and (named or best_level(qdir, name, s) >= 3)]
    checked, longest = 0, 0.0
    with tempfile.TemporaryDirectory() as tmp:
        for seg in todo:
            # the first segment always runs (the caller checks its own deadline first)
            if budget and checked and time.time() - t0 + longest > budget:
                break
            t1 = time.time()
            done[seg] = check(qdir, name, seg, acc, where[seg], annot_dir, tmp)
            checked += 1
            write(out, done)
            longest = max(longest, time.time() - t1)
    if not os.path.exists(out):
        write(out, done)
    left = len(todo) - checked
    rows = list(done.values())
    print(f"{qdir}: triage of {checked} segments, {len(rows)} in the table; "
          f"{sum(1 for r in rows if coding(r['rnacode_p']))} with RNAcode p < {CODING_P:g}, "
          f"{sum(1 for r in rows if str(r['haca_boxes']) not in ('', '0'))} with H/ACA-like boxes"
          + (f"; budget reached with {left} left" if left else ""), file=sys.stderr)
    sys.exit(3 if left else 0)


if __name__ == "__main__":
    main()
