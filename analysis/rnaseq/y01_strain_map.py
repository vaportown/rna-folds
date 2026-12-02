#!/usr/bin/env python3
"""Place y01's parts in other strains by aligning their hits to the frozen model.

Usage: y01_strain_map.py <frozen cm> <out dir> name=genome.fna.gz:contig:from-to ...

E. paludis's own frozen segment (2,623,386-2,623,550, in the script) is aligned
with the strains' hits (cmalign, the model's match columns). For each landmark
of E. paludis, the strain position in the same match column is printed (or the
nearest residue when the strain has a gap there).
"""
import gzip
import os
import subprocess
import sys

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
EPAL_FROM = 2623386
EPAL = ("GTCGCGCAGGATCACTAATTTTGAGTTTGCCGCGAAGGGCCTCCCTCTTCGCGGCAGCAACAACGCCGCA"
        "TAGCGTGAGGGTGCCAGCACGGTGAGCATCAACCACCCACTGGCGGCGTATCTGACGGGAGACAGGAGTA"
        "ACACAATGCAGAAACTGCAATATCT")
LANDMARKS = [
    ("helix 2, 5' end", 2623449), ("helix 2/3 core start", 2623458), ("helix 4, 5' strand", 2623465),
    ("helix 4, loop", 2623473), ("helix 4, 3' strand end", 2623485), ("helix 3 3' end", 2623495),
    ("helix 2, 3' end", 2623503), ("SD GGGAG", 2623512), ("SD AGGAG", 2623519), ("atpE ATG", 2623531),
]
COMP = str.maketrans("ACGTN", "TGCAN")


def contig_seq(path, contig):
    seq, on = [], False
    fh = gzip.open(path, "rt", encoding="ascii") if path.endswith(".gz") else open(path, encoding="ascii")
    for ln in fh:
        if ln.startswith(">"):
            if on:
                break
            on = ln[1:].split()[0] == contig
        elif on:
            seq.append(ln.strip())
    return "".join(seq).upper()


def main():
    cm, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    recs = [("Epal", EPAL_FROM, 1, EPAL)]
    for arg in sys.argv[3:]:
        name, spec = arg.split("=", 1)
        path, contig, rng = spec.rsplit(":", 2)
        a, b = (int(x) for x in rng.split("-"))
        g = contig_seq(path, contig)
        if a <= b:
            recs.append((name, a, 1, g[a - 1:b]))
        else:
            recs.append((name, a, -1, g[b - 1:a].translate(COMP)[::-1]))
    fa = os.path.join(out, "strains.fa")
    with open(fa, "w", encoding="ascii") as fh:
        for name, a, sgn, s in recs:
            fh.write(f">{name}\n{s}\n")
    sto = os.path.join(out, "strains.sto")
    subprocess.run([os.path.join(ENV, "cmalign"), "-o", sto, cm, fa], check=True, capture_output=True)
    rows, rf = {}, ""
    for ln in open(sto, encoding="ascii"):
        if ln.startswith("#=GC RF"):
            rf += ln.split()[2]
        elif ln.strip() and not ln.startswith("#") and not ln.startswith("//"):
            n, s = ln.split()
            rows[n] = rows.get(n, "") + s
    # genome position of each alignment column, per row
    pos = {}
    for name, a, sgn, s in recs:
        r, k, p = rows[name], 0, []
        for ch in r:
            if ch.isalpha():
                p.append(a + sgn * k)
                k += 1
            else:
                p.append(None)
        pos[name] = p
    epal_col = {p: c for c, p in enumerate(pos["Epal"]) if p is not None}
    names = [n for n, *_ in recs]
    print("landmark".ljust(26) + "".join(n.rjust(12) for n in names))
    for label, p in LANDMARKS:
        c = epal_col[p]
        cells = []
        for n in names:
            q = pos[n][c]
            if q is None:
                left = next((pos[n][x] for x in range(c, -1, -1) if pos[n][x] is not None), None)
                cells.append(f"~{left}" if left else "-")
            else:
                cells.append(str(q))
        print(f"{label:<26}" + "".join(x.rjust(12) for x in cells))
    print("\nalignment (match columns upper case in RF):")
    for n in names:
        print(f"{n:<10} {rows[n]}")
    print(f"{'RF':<10} {rf}")


if __name__ == "__main__":
    main()
