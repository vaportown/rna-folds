#!/usr/bin/env python3
"""heldout_overlap.py <prereg dir> <lead> <test dir> <members.tsv>
How independent a held-out test's hits are of the frozen alignment:
per hit, whether its genome shares a GTDB species with a seen genome, and its
highest identity to a frozen row (both aligned to the test's frozen.noss.cm,
match columns, positions where both have a residue). Writes <test dir>/overlap.tsv."""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prereg
ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
pdir, lead, tdir, members = sys.argv[1:5]
key = lambda a: re.sub(r"^(RS_|GB_)", "", a)[4:].split(".")[0]
seen = [l.strip() for l in open(os.path.join(pdir, lead + ".seen.txt")) if l.strip()]
sp_of = {}
for ln in open(members):
    f = ln.split("\t")
    if f[0] != "accession":
        sp_of[key(f[0])] = f[1]
seen_sp = {sp_of[key(a)] for a in seen if key(a) in sp_of}
order, seqs, _ = prereg.read_sto(os.path.join(pdir, lead + ".cacofold.sto"))
fa = os.path.join(tdir, "overlap.fa")
with open(fa, "w") as fh:
    for k, n in enumerate(order):
        fh.write(f">F{k}\n" + "".join(c for c in seqs[n] if c.isalpha()).upper().replace("U", "T") + "\n")
    name = None
    for ln in open(os.path.join(tdir, "hits.fa")):
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            fh.write(ln if name != "QUERY" else ">QUERY\n")
        else:
            fh.write(ln)
sto = os.path.join(tdir, "overlap.sto")
subprocess.run([os.path.join(ENV, "cmalign"), "--cpu", "2", "-o", sto, os.path.join(tdir, "frozen.noss.cm"), fa],
               check=True, capture_output=True)
names, a, gc = prereg.read_sto(sto)
m = [k for k, c in enumerate(gc["RF"]) if c not in ".~"]
row = {n: "".join(a[n][k] for k in m).upper() for n in names}
F = [n for n in names if re.fullmatch(r"F\d+", n)]
out = []
for n in names:
    if n in F or n == "QUERY":
        continue
    best = (0.0, 0)
    for f in F:
        both = [(x, y) for x, y in zip(row[n], row[f]) if x.isalpha() and y.isalpha()]
        if both:
            idv = sum(x == y for x, y in both) / len(both)
            best = max(best, (idv, len(both)))
    acc = n.split("|")[0]
    out.append((n, acc, sp_of.get(key(acc), ""), int(sp_of.get(key(acc), "") in seen_sp), best[0], best[1]))
with open(os.path.join(tdir, "overlap.tsv"), "w") as fh:
    fh.write("hit\taccession\tspecies_rep\tseen_species\tmax_id\toverlap_nt\n")
    for r in out:
        fh.write("\t".join(str(x) for x in r[:5]) + f"\t{r[5]}\n")
ids = sorted(r[4] for r in out)
same_sp = sum(r[3] for r in out)
print(f"{lead} {os.path.basename(tdir)}: {len(out)} hits, {same_sp} from a seen genome's species, "
      f"{sum(1 for r in out if r[4] >= 0.999)} identical, {sum(1 for r in out if r[4] >= 0.95)} >=95%, "
      f"{sum(1 for r in out if r[4] >= 0.90)} >=90%, median max id {ids[len(ids)//2]:.2f}")
