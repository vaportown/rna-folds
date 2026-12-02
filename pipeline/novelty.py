#!/usr/bin/env python3
"""Check candidate motifs against published ones.

Usage: novelty.py <out.tsv> <refs.hmm> <root> <candidates.tsv> --exp NAME
                  [--all] [--evalue 1e-5] [--per 400] [--Z 0.1] [--cpu 3]

<refs.hmm> holds one nucleotide profile HMM per published motif, named
set|motif (hmmbuild --dna of the alignment that novelty_refs.py sto --msa
writes). For each row of <candidates.tsv> (candidates.py output) with
candidate = 1, or every row with --all, up to --per sequences of the
segment's last expansion round (<root>/<query>/<NAME>/<segment>/r2.fa, else
r1.fa) are pooled into one target file, and every reference model searches it
(nhmmer). Hits with E <= --evalue are grouped by candidate and reference motif.

E-values are per reference model, and there are thousands of models, so the
default threshold is strict. They are computed for a database of --Z Mb (nhmmer
-Z, default 0.1: one large candidate, 400 homologs of about 250 nt), not for the
pooled file, so a candidate's hits do not depend on how many others share the
run. Rfam's T-box HMM hits 92 of q00401's 334 homologs searched alone (62 kb),
80 at -Z 0.1, and 72 when pooled with five other candidates without -Z. Most
homolog sets are far smaller (median 5 kb in O. oeni), so 0.1 is conservative
for them. Per candidate the table gives the sequences
searched, the number of motifs hit, the best motif (lowest E-value) with its
E-value, the strand of the candidate's sequences it matched (- means the
published motif is the other orientation of the same locus) and how many of
the candidate's sequences it hit, and up to five further motifs as
set|motif:E:sequences. A real match hits many of a candidate's sequences; a
lone hit near the threshold is worth a look before it counts. A candidate
with no hit is in none of the reference sets at this threshold.
"""
import csv
import os
import subprocess
import sys
import tempfile

NHMMER = os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "nhmmer")


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def main(argv):
    opts = {"--exp": None, "--evalue": "1e-5", "--per": "400", "--Z": "0.1", "--cpu": "3"}
    every = "--all" in argv
    argv = [a for a in argv if a != "--all"]
    args, i = [], 0
    while i < len(argv):
        if argv[i] in opts:
            opts[argv[i]] = argv[i + 1]
            i += 2
        else:
            args.append(argv[i])
            i += 1
    if len(args) != 4 or not opts["--exp"]:
        sys.exit(__doc__)
    out, refs, root, table = args
    evalue, per, cpu, exp = float(opts["--evalue"]), int(opts["--per"]), opts["--cpu"], opts["--exp"]
    with open(table) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if every or r.get("candidate") == "1"]
    work = tempfile.mkdtemp(prefix="novelty.", dir=os.path.dirname(os.path.abspath(out)))
    target, tbl = os.path.join(work, "targets.fa"), os.path.join(work, "hits.tbl")
    searched = []
    with open(target, "w") as ft:
        for k, r in enumerate(rows):
            d = os.path.join(root, r["query"], exp, r["segment"])
            fa = next((os.path.join(d, f) for f in ("r2.fa", "r1.fa") if os.path.exists(os.path.join(d, f))), None)
            n = 0
            if fa:
                for name, seq in read_fasta(fa):
                    if n == per:
                        break
                    n += 1
                    ft.write(">c%d|%d\n%s\n" % (k, n, seq.upper().replace("U", "T")))
            else:
                print("no sequences for %s %s" % (r["query"], r["segment"]), file=sys.stderr)
            searched.append(n)
    if sum(searched):
        subprocess.run([NHMMER, "--cpu", cpu, "--noali", "--tblout", tbl, "-E", str(evalue), "-Z", opts["--Z"],
                        "-o", os.devnull, refs, target], check=True)
    hits = {}  # (row, motif) -> [best E, strand of best, set of sequences hit]
    if os.path.exists(tbl):
        with open(tbl) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 13 or float(f[12]) > evalue:
                    continue
                k = int(f[0].split("|")[0][1:])
                h = hits.setdefault((k, f[2]), [float(f[12]), f[11], set()])
                if float(f[12]) < h[0]:
                    h[0], h[1] = float(f[12]), f[11]
                h[2].add(f[0])
    cols = ["query", "segment", "class", "level", "fold_level", "seqs_searched", "motifs_hit", "best_motif",
            "best_evalue", "best_strand", "best_seqs_hit", "other_motifs"]
    novel = 0
    with open(out + ".part", "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for k, r in enumerate(rows):
            mine = sorted(((m, h) for (kk, m), h in hits.items() if kk == k), key=lambda x: (x[1][0], -len(x[1][2])))
            best = mine[0] if mine else None
            others = ";".join("%s:%.2g:%d" % (m, h[0], len(h[2])) for m, h in mine[1:6])
            fo.write("\t".join(str(x) for x in [
                r["query"], r["segment"], r.get("class", ""), r.get("level", ""), r.get("fold_level", ""),
                searched[k], len(mine), best[0] if best else "", "%.2g" % best[1][0] if best else "",
                best[1][1] if best else "", len(best[1][2]) if best else "", others]) + "\n")
            novel += searched[k] > 0 and not mine
    os.replace(out + ".part", out)
    for p in (target, tbl):
        if os.path.exists(p):
            os.remove(p)
    os.rmdir(work)
    print("%d segments searched, %d with no published motif at E <= %g" % (len(rows), novel, evalue))


if __name__ == "__main__":
    main(sys.argv[1:])
