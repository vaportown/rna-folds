#!/usr/bin/env python3
"""Set y14 beside the 23S GTPase-associated centre and Rfam's L10 leader.

Usage: gtpc_compare.py <genome.fna.gz> <contig> <y14 from> <y14 to> <out dir> [<i-j> ...]

1. The genome's own copies of the 23S GTPase-associated centre (GAC, the
   L11-binding 58-nt domain, E. coli 23S 1051-1108) are found with blastn-short
   (word size 7) of the E. coli 58-mer. The E. coli sequence below is written
   from memory, so it serves only as a probe: what is compared is each hit,
   extended to the probe's full 58 nt. Each distinct copy is folded (RNAfold).
2. y14's segment of the same genome is printed with its curated pairs (genome
   positions i-j) and folded alone for comparison.
3. Rfam RF00557 (L10_leader): its consensus (cmemit -c) aligned back to the
   model, to print it with SS_cons.
The uncompressed genome is written to <out dir> for blastn and deleted at the end.
"""
import gzip
import os
import subprocess
import sys

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
BLASTN = os.path.join(os.environ.get("RNA_FOLDS_BIN", ""), "blastn")
RFAM = os.path.join(os.environ.get("RNA_FOLDS_DATA", os.path.join(os.environ.get("RNA_FOLDS_ROOT", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), "data")), "ref/rfam-15.1/Rfam.cm")
PROBE = "GCCAGGATGTTGGCTTAGAAGCAGCCATCATTTAAAGAAAGCGTAATAGCTCACTGGT"
COMP = str.maketrans("ACGTN", "TGCAN")


def rnafold(seq):
    p = subprocess.run([os.path.join(ENV, "RNAfold"), "--noPS"], input=seq + "\n", capture_output=True,
                       text=True, check=True)
    return p.stdout.splitlines()[1]


def main():
    gpath, contig, y0, y1, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    pairs = [tuple(int(x) for x in a.split("-")) for a in sys.argv[6:]]
    os.makedirs(out, exist_ok=True)
    fna = os.path.join(out, "genome.fna")
    seqs, cur = {}, None
    with gzip.open(gpath, "rt", encoding="ascii") as fh, open(fna, "w", encoding="ascii") as w:
        for ln in fh:
            w.write(ln)
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(ln.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    probe = os.path.join(out, "probe.fa")
    open(probe, "w", encoding="ascii").write(f">gac_1051_1108\n{PROBE}\n")
    p = subprocess.run([BLASTN, "-task", "blastn-short", "-word_size", "7", "-evalue", "1e-5", "-query", probe,
                        "-subject", fna, "-outfmt", "6 sseqid sstart send qstart qend pident evalue"],
                       capture_output=True, text=True, check=True)
    os.remove(fna)
    copies = {}
    for ln in p.stdout.splitlines():
        sid, ss, se, qs, qe, pid, ev = ln.split("\t")
        ss, se, qs, qe = int(ss), int(se), int(qs), int(qe)
        g = seqs[sid]
        if ss <= se:
            a, b = ss - (qs - 1), se + (len(PROBE) - qe)
            s = g[a - 1:b]
        else:
            a, b = se - (len(PROBE) - qe), ss + (qs - 1)
            s = g[a - 1:b].translate(COMP)[::-1]
        copies.setdefault(s, []).append(f"{sid}:{a}-{b}{'+' if ss <= se else '-'} ({pid}% id, E {ev})")
    print(f"GAC copies (blastn-short of the E. coli 1051-1108 probe): {sum(len(v) for v in copies.values())} hits, "
          f"{len(copies)} distinct")
    for s, where in copies.items():
        r = s.replace("T", "U")
        print(f"  {'; '.join(where)}\n  {r}\n  {rnafold(r)}")
    g = seqs[contig][y0 - 1:y1].replace("T", "U")
    ss = ["."] * len(g)
    for i, j in pairs:
        ss[i - y0], ss[j - y0] = "(", ")"
    print(f"\ny14, {contig}:{y0}-{y1}, curated pairs\n  {g}\n  {''.join(ss)}\n  RNAfold alone:\n  {rnafold(g)}")
    cm = os.path.join(out, "rf00557.cm")
    subprocess.run([os.path.join(ENV, "cmfetch"), "-o", cm, RFAM, "RF00557"], check=True, capture_output=True)
    cons = subprocess.run([os.path.join(ENV, "cmemit"), "-c", cm], capture_output=True, text=True, check=True).stdout
    cfa = os.path.join(out, "rf00557.cons.fa")
    open(cfa, "w", encoding="ascii").write(cons)
    sto = os.path.join(out, "rf00557.cons.sto")
    subprocess.run([os.path.join(ENV, "cmalign"), "-o", sto, cm, cfa], check=True, capture_output=True)
    row, ssc = "", ""
    for ln in open(sto, encoding="ascii"):
        if ln.startswith("#=GC SS_cons"):
            ssc += ln.split()[2]
        elif ln.strip() and not ln.startswith("#") and not ln.startswith("//"):
            row += ln.split()[1]
    print(f"\nRfam RF00557 (L10_leader) consensus and SS_cons\n  {row}\n  {ssc}")


if __name__ == "__main__":
    main()
