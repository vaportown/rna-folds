#!/usr/bin/env python3
"""Assign newer NCBI assemblies to species with skani, as
prereg/archaea/README.md fixed for its list 2 ("Held-out genomes, fixed now").

Usage: skani_assign.py <store> <reps.txt> <ncbi.tsv> <out dir> [--threads N] [--skani PATH]

<reps.txt> holds the species representatives to assign to, one accession per
line (GTDB r232's 48 f__Sulfolobaceae representatives). <ncbi.tsv> is
prereg/archaea/ncbi_sulfolobaceae_not_in_gtdb_r232.tsv. Every genome needs
<acc>.fna.gz in <store>. The steps:

1. Each NCBI assembly is compared with every representative (skani dist, with
   the assembly as the query). An assembly with an ANI of at least 95% to a
   representative, over at least 50% of the assembly (skani's
   Align_fraction_query), belongs to that representative's species. If several
   qualify, the highest ANI wins. Such an assembly is not added.
2. The rest are ordered most complete first. The README says completeness is
   CheckM's where NCBI reports it, else assembly length. Here, assemblies with
   a CheckM completeness come first, highest first; those without follow,
   longest first; ties go by accession. assign.tsv records whether a
   length-only order would have chosen a different first assembly for any
   cluster.
3. They are clustered greedily in that order. Each joins the first cluster
   whose first assembly it matches at the same threshold (ANI >= 95% over >= 50%
   of the joining assembly, from skani dist of the rest against the rest), or
   starts a new cluster.
4. Each cluster's first assembly is added.

Writes into <out dir>:
- skani_reps.tsv and skani_rest.tsv: skani's raw output;
- assign.tsv: one row per NCBI assembly, with its rank, the species it was
  assigned to or its cluster, and whether it is added;
- added.tsv: the added assemblies in dense_pick.py's columns (stratum "ncbi",
  assembly_name "-", category the NCBI organism name). Their taxonomy is
  d__Archaea;p__Thermoproteota;c__Thermoprotei_A;o__Sulfolobales;
  f__Sulfolobaceae;g__<the genus NCBI names, empty for "Sulfolobaceae
  archaeon">;s__<accession>. It is used only to count genera;
- skani_version.txt: the version and the commands.
"""
import csv
import os
import subprocess
import sys

ANI, AF = 95.0, 50.0
TAX = "d__Archaea;p__Thermoproteota;c__Thermoprotei_A;o__Sulfolobales;f__Sulfolobaceae"


def acc_of(path):
    return os.path.basename(path).removesuffix(".fna.gz")


def skani(exe, threads, queries, refs, out, outdir):
    ql, rl = (os.path.join(outdir, x) for x in ("q.list", "r.list"))
    for path, accs in ((ql, queries), (rl, refs)):
        with open(path, "w", encoding="ascii") as fh:
            fh.write("".join(a + "\n" for a in accs))
    cmd = [exe, "dist", "-t", str(threads), "--ql", ql, "--rl", rl, "-o", out + ".part"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=open(out + ".log", "w"))
    os.replace(out + ".part", out)
    os.remove(ql)
    os.remove(rl)
    return cmd


def read_pairs(path):
    """{(query acc, ref acc): (ANI, AF of the query, AF of the ref)}"""
    pairs = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pairs[(acc_of(r["Query_file"]), acc_of(r["Ref_file"]))] = (
                float(r["ANI"]), float(r["Align_fraction_query"]), float(r["Align_fraction_ref"]))
    return pairs


def match(pairs, q, r):
    v = pairs.get((q, r))
    return v is not None and v[0] >= ANI and v[1] >= AF


def genus(organism):
    g = organism.split()[0] if organism.strip() else ""
    return "" if g == "Sulfolobaceae" else g


def cluster(order, pairs):
    """Greedy clustering: {acc: first assembly of its cluster}."""
    firsts, of = [], {}
    for a in order:
        for f in firsts:
            if match(pairs, a, f):
                of[a] = f
                break
        else:
            firsts.append(a)
            of[a] = a
    return of


def main():
    argv = sys.argv[1:]
    opts = {"--threads": "4", "--skani": "skani"}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = argv.pop(0)
        else:
            pos.append(x)
    store, reps_txt, ncbi_tsv, outdir = pos
    os.makedirs(outdir, exist_ok=True)
    reps = [ln.split()[0] for ln in open(reps_txt, encoding="ascii") if ln.strip()]
    with open(ncbi_tsv, encoding="utf-8") as fh:
        ncbi = list(csv.DictReader(fh, delimiter="\t"))
    path = lambda a: os.path.join(store, a + ".fna.gz")  # noqa: E731
    missing = [a for a in reps + [r["accession"] for r in ncbi] if not os.path.exists(path(a))]
    if missing:
        sys.exit(f"{len(missing)} genomes missing from {store}: {' '.join(missing[:5])}")
    cmds = []
    out1 = os.path.join(outdir, "skani_reps.tsv")
    if not os.path.exists(out1):
        cmds.append(skani(opts["--skani"], opts["--threads"], [path(r["accession"]) for r in ncbi],
                          [path(a) for a in reps], out1, outdir))
    vs_reps = read_pairs(out1)
    assigned = {}
    for r in ncbi:
        a = r["accession"]
        best = max(((vs_reps[(a, s)][0], s) for s in reps if match(vs_reps, a, s)), default=None)
        if best:
            assigned[a] = best[1]
    rest = [r for r in ncbi if r["accession"] not in assigned]

    def completeness(r):
        c = r["checkm_completeness"].strip()
        return (0, -float(c), -int(r["size"]), r["accession"]) if c else (1, 0.0, -int(r["size"]), r["accession"])

    order = [r["accession"] for r in sorted(rest, key=completeness)]
    by_len = [r["accession"] for r in sorted(rest, key=lambda r: (-int(r["size"]), r["accession"]))]
    out2 = os.path.join(outdir, "skani_rest.tsv")
    if rest and not os.path.exists(out2):
        cmds.append(skani(opts["--skani"], opts["--threads"], [path(a) for a in order],
                          [path(a) for a in order], out2, outdir))
    vs_rest = read_pairs(out2) if rest else {}
    of = cluster(order, vs_rest)
    of_len = cluster(by_len, vs_rest)
    members = {}
    for a, f in of.items():
        members.setdefault(f, set()).add(a)
    members_len = {}
    for a, f in of_len.items():
        members_len.setdefault(f, set()).add(a)
    same = sorted(map(sorted, members.values())) == sorted(map(sorted, members_len.values()))
    differs = sum(1 for f, m in members.items() if len(m) > 1 and of_len[f] != f)
    rank = {a: i + 1 for i, a in enumerate(order)}
    with open(os.path.join(outdir, "assign.tsv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "organism", "checkm_completeness", "size", "rank",
                    "species_rep", "rep_ani", "rep_af_query", "cluster_first", "cluster_size",
                    "added", "first_by_length"])
        for r in ncbi:
            a = r["accession"]
            if a in assigned:
                s = assigned[a]
                v = vs_reps[(a, s)]
                w.writerow([a, r["organism"], r["checkm_completeness"], r["size"], "", s,
                            f"{v[0]:.2f}", f"{v[1]:.2f}", "", "", 0, ""])
            else:
                f = of[a]
                w.writerow([a, r["organism"], r["checkm_completeness"], r["size"], rank[a], "", "", "",
                            f, len(members[f]), int(f == a), of_len[a]])
    with open(os.path.join(outdir, "added.tsv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "stratum", "assembly_name", "contigs", "genome_size", "category", "taxonomy"])
        for r in ncbi:
            a = r["accession"]
            if a not in assigned and of[a] == a:
                w.writerow([a, "ncbi", "-", r["contigs"], r["size"], r["organism"],
                            f"{TAX};g__{genus(r['organism'])};s__{a}"])
    if cmds:
        v = subprocess.run([opts["--skani"], "--version"], capture_output=True, text=True, check=True).stdout
        with open(os.path.join(outdir, "skani_version.txt"), "a", encoding="utf-8") as fh:
            fh.write(v.strip() + "\n" + "".join(" ".join(c) + "\n" for c in cmds))
    print(f"{len(ncbi)} NCBI assemblies: {len(assigned)} in a representative's species, "
          f"{len(rest)} in {len(members)} new clusters, {len(members)} added; a length-only order "
          f"gives {'the same clusters' if same else 'different clusters'}, "
          f"{differs} clusters with another first assembly", file=sys.stderr)


if __name__ == "__main__":
    main()
