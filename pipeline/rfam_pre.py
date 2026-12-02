#!/usr/bin/env python3
"""Move segments that Rfam already explains, or that look tRNA-derived, to the
end of a query's expansion list.

Usage: rfam_pre.py <query dir> <Rfam dir> --exp NAME [--top 200] [--cpu 3]
                   [--evalue 1e-5] [--trna-bits 9]

Known structured RNAs are broadly conserved, so they rank near the top of
tier2.py's list, and expanding one costs as much as expanding an unknown
segment but can only find it again. In the first wave of three yield genomes,
27 of 157 expanded segments had a full-Rfam hit (15 of 60 in Caldilinea),
counting only segments with a significant pair, the ones rfam_full.py scans.

tRNA-derived segments (attachment sites of integrative elements, tRNA-derived
repeats) covary like the tRNAs they come from, but hold only pieces of them, so
Rfam misses them at this E-value and the tRNA check after the expansion
(trna_check.py) is what classes them. Rfam's tRNA model, run without its HMM
filters on the query sequence alone, scores 9 bits or more on 10 of the 11
tRNA-derived segments at L3 in the candidate tables of recall genomes 34, 45
and 65 and the first waves of Caldilinea, Coraliomargarita, Methylacidiphilum
and Tichowtungia (9.3 to 45.4 bits), on none of the 5 structured ones (two
published motifs and two AdoCbl riboswitch pieces among them; none scores even
0 bits) and on 6 of 16 repeats. Of the 647 segments expanded by then, 66 scored
that much: 27 also hit an Rfam family at E <= 1e-5 (14 tmRNAs, 11 tRNA or
tRNA-Sec genes, one 5S rRNA, one cobalamin riboswitch); 9 more lie on annotated
tRNA genes that the filtered scan missed (five tRNA-Leu, whose long variable
arm the HMM stages drop, three tRNA-Pro and one of unknown type); 17 are
tRNA-derived (shares of 0.84 to 1.0 in trna_check.py); 6 are repeats; 3 have
no significant pair; 4 were not classed yet. None was a structured candidate.

This scans the query sequence (first record of seg/<id>.fa) of every segment
in the first --top ranks of <query dir>/tier2.txt that has no expansion yet
(<query dir>/<NAME>/<id>.json) against all of Rfam, with rfam_full.py's
settings (cmscan --rfam, E <= --evalue, clan competition), and with Rfam's tRNA
model (cmsearch --nohmm --notrunc, --trna-bits or more), and rewrites
tier2.txt in this order: the expanded segments, the scanned segments without a
hit, the rest of the list, the scanned segments with only a tRNA-model hit, the
scanned segments with an Rfam hit. Each part keeps tier2.py's order, so ranks
already expanded stay where they were and a wave in progress keeps its finished
segments; the moved segments are expanded last, not dropped. The first run
copies tier2.txt to tier2.rank.txt, and every run starts from that copy. The
scans are written to <query dir>/rfam_pre.tbl (cmscan --fmt 2) and
<query dir>/rfam_pre.trna.tbl.
"""
import os
import subprocess
import sys

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")


def hits(tbl, col):
    with open(tbl, encoding="utf-8") as fh:
        return {line.split()[col] for line in fh if not line.startswith("#")}


def main():
    argv = sys.argv[1:]
    opts = {"--exp": "", "--top": 200, "--cpu": 3, "--evalue": 1e-5, "--trna-bits": 9.0}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = type(opts[x])(argv.pop(0))
        else:
            pos.append(x)
    qdir, rfam = pos
    if not opts["--exp"]:
        sys.exit("rfam_pre.py: --exp NAME is required")
    ranked = os.path.join(qdir, "tier2.rank.txt")
    cur = os.path.join(qdir, "tier2.txt")
    if not os.path.exists(ranked):
        with open(cur, encoding="ascii") as fh, open(ranked + ".part", "w", encoding="ascii") as out:
            out.write(fh.read())
        os.replace(ranked + ".part", ranked)
    with open(ranked, encoding="ascii") as fh:
        order = [ln.strip() for ln in fh if ln.strip()]
    edir = os.path.join(qdir, opts["--exp"])
    done = {s for s in order if os.path.exists(os.path.join(edir, s + ".json"))}
    scan = [s for s in order[:opts["--top"]] if s not in done]
    fa = os.path.join(qdir, "rfam_pre.fa")
    with open(fa, "w", encoding="ascii") as out:
        for seg in scan:
            with open(os.path.join(qdir, "seg", seg + ".fa"), encoding="ascii") as fh:
                fh.readline()
                out.write(f">{seg}\n{fh.readline().strip()}\n")
    tbl = os.path.join(qdir, "rfam_pre.tbl")
    ttbl = os.path.join(qdir, "rfam_pre.trna.tbl")
    rf, tr = set(), set()
    if scan:
        cpu = str(opts["--cpu"])
        subprocess.run([os.path.join(ENV, "cmscan"), "--cpu", cpu, "--rfam", "-E", str(opts["--evalue"]),
                        "--nohmmonly", "--fmt", "2", "--clanin", os.path.join(rfam, "Rfam.clanin"),
                        "--oclan", "--tblout", tbl + ".part", "-o", os.devnull,
                        os.path.join(rfam, "Rfam.cm"), fa], check=True)
        os.replace(tbl + ".part", tbl)
        rf = hits(tbl, 3)
        cm = os.path.join(qdir, "rfam_pre.trna.cm")
        with open(cm, "w", encoding="ascii") as fh:
            subprocess.run([os.path.join(ENV, "cmfetch"), os.path.join(rfam, "Rfam.cm"), "tRNA"],
                           stdout=fh, check=True)
        try:
            subprocess.run([os.path.join(ENV, "cmsearch"), "--cpu", cpu, "--nohmm", "--notrunc",
                            "-T", str(opts["--trna-bits"]), "--tblout", ttbl + ".part",
                            "-o", os.devnull, cm, fa], check=True)
        finally:
            os.remove(cm)
        os.replace(ttbl + ".part", ttbl)
        tr = hits(ttbl, 0) - rf
    scanned = set(scan)
    new = ([s for s in order if s in done]
           + [s for s in scan if s not in rf and s not in tr]
           + [s for s in order if s not in done and s not in scanned]
           + [s for s in scan if s in tr]
           + [s for s in scan if s in rf])
    assert sorted(new) == sorted(order)
    with open(cur + ".part", "w", encoding="ascii") as out:
        out.write("".join(s + "\n" for s in new))
    os.replace(cur + ".part", cur)
    print(f"{qdir}: {len(scan)} unexpanded segments scanned, {len(rf)} with an Rfam hit and "
          f"{len(tr)} more with a tRNA-model hit moved to the end of the list", file=sys.stderr)


if __name__ == "__main__":
    main()
