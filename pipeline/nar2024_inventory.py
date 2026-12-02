#!/usr/bin/env python3
"""Inventory the 2024 NAR 50-genome supplement (Stockholm motif files).

Usage: nar2024_inventory.py <Publication dir> <out.tsv>

File names look like SRC-36-2-NC_003155_5_IGR_78_7477907_7478289.sto:
category, genome number, motif number, RefSeq accession with version,
IGR index, and the IGR's start and end in the query genome.
"""
import os
import re
import sys

HEAD = re.compile(r"^(?P<cat>[A-Za-z]+)-(?P<genome>\d+)[-_](?P<num>\d+[A-Za-z]?)")
ACC = re.compile(r"(?P<acc>N[CZ]_\d+)(?:_(?P<ver>\d+))?")
IGR = re.compile(r"IGR[_-]+(?:IGR_)?(?P<igr>\d+)")
COORDS = re.compile(r"_(?P<start>\d+)_(?P<end>\d+)(?:\.sto)+$")


def parse_name(f):
    h, a, g, c = HEAD.match(f), ACC.search(f), IGR.search(f), COORDS.search(f)
    if not (h and a and c):
        return None
    d = h.groupdict()
    d["acc"], d["ver"] = a.group("acc"), a.group("ver") or "?"
    d["igr"] = g.group("igr") if g else "?"
    d["start"], d["end"] = c.group("start"), c.group("end")
    return d


def read_sto(path):
    nseq, names, ss, rf_len = 0, set(), "", 0
    seqs = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#=GC SS_cons"):
                ss += line.split(None, 2)[2].strip()
            elif line.startswith("#") or line.startswith("//") or not line.strip():
                continue
            else:
                parts = line.split()
                if len(parts) >= 2:
                    seqs.setdefault(parts[0], []).append(parts[1])
    nseq = len(seqs)
    alen = len("".join(next(iter(seqs.values())))) if seqs else 0
    npairs = sum(ss.count(c) for c in "<([{")
    return nseq, alen, len(ss), npairs, list(seqs)


def main():
    root, out = sys.argv[1], sys.argv[2]
    rows, seen, bad, dups = [], set(), [], []
    for dirpath, _, files in os.walk(root):
        for f in files:
            if f.startswith("._") or not f.endswith(".sto"):
                continue
            d = parse_name(f)
            if not d:
                bad.append(os.path.join(dirpath, f))
                continue
            key = (d["cat"], d["genome"], d["num"])
            if key in seen:
                dups.append(os.path.join(dirpath, f))
                continue
            seen.add(key)
            p = os.path.join(dirpath, f)
            nseq, alen, sslen, npairs, names = read_sto(p)
            gdir = os.path.relpath(p, root).split(os.sep)[0]
            rows.append([gdir, d["cat"], d["genome"], d["num"],
                         d["acc"] + "." + d["ver"], d["igr"], d["start"], d["end"],
                         str(nseq), str(alen), str(sslen), str(npairs),
                         os.path.relpath(p, root)])
    rows.sort(key=lambda r: (int(r[2]), r[1], r[3]))
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\t".join(["genome_dir", "category", "genome", "num", "accession",
                            "igr", "start", "end", "nseq", "alen", "ss_len",
                            "n_open_pairs", "path"]) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(f"{len(rows)} motifs; {len(bad)} unparsed names; {len(dups)} duplicate ids skipped", file=sys.stderr)
    for b in dups[:10]:
        print("  duplicate:", os.path.relpath(b, root), file=sys.stderr)
    for b in bad[:20]:
        print("  unparsed:", os.path.relpath(b, root), file=sys.stderr)


if __name__ == "__main__":
    main()
