#!/usr/bin/env python3
"""Reference sequences of published RNA motifs, for the novelty check (novelty.py).

Usage: novelty_refs.py sto <out.fa> <set>=<path> [<set>=<path> ...] [--msa <out.sto>]
       novelty_refs.py coords <out.fa> <set> <table.tsv> [--sleep S] [--msa <out.sto>]
       novelty_refs.py rfam <out.hmm> <Rfam.cm>

sto:    every Stockholm alignment under each <path> (a directory, searched
        recursively for *.sto and *.stk, skipping macOS ._ files, or a single
        file, which may hold several alignments). Each alignment's sequences
        are written ungapped, in upper case with T for U, as >set|motif|n,
        where motif is the file name without its extension (with :k added for
        the k-th alignment of a file that holds several). Identical sequences
        of a motif are written once, also when the motif comes in several
        files, and sequences shorter than 20 nt are dropped, as are protein
        alignments (under 90% A, C, G, T, U and N). <out.fa> is
        replaced only when every path has been read. With --msa, the
        alignments are also written to <out.sto> as one multi-alignment
        Stockholm file, each named set|motif (#=GF ID), with gaps as '-' and
        letters other than the IUPAC nucleotide codes as N, for hmmbuild; an
        alignment whose rows differ in length is left out of it.
coords: a tab-separated table with a header line whose first column is a
        location, <accession>/<a>-<b> (minus strand when a > b), and whose
        second is the motif name, such as the supplementary table of Stav et
        al. 2019. Each location's sequence is fetched from NCBI (efetch, one
        request per location, S seconds apart, default 0.4) into the cache
        <out.fa>.cache, so an interrupted run resumes, and <out.fa> is written
        from the cache as >set|motif|n <location>. Motifs named "Unnamed" (or
        left blank or 0) are kept apart, each named after its location. With
        --msa, each location is also written to <out.sto> as a one-sequence
        alignment named set|motif|n, for hmmbuild.

rfam:   the profile HMM that Infernal stores with each Rfam model (its
        filter HMM, HMMER3/f, calibrated) is copied from <Rfam.cm> to <out.hmm>,
        named rfam|<family>, with its alphabet set to DNA (the emission order
        A, C, G, U is kept, U read as T), so that nhmmer can search with the
        Rfam models and the motif HMMs (hmmbuild --dna of the sto --msa file)
        from one file. novelty.py then also catches a candidate whose own
        sequence escapes cmscan (rfam_full.py's strict --rfam filters miss
        partial elements) while its homologs match a family.

Prints, per set, the motifs and sequences written.
"""
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

MIN_LEN = 20
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
LOC = re.compile(r"^([A-Za-z]{1,6}_?[A-Za-z0-9]+(?:\.\d+)?)/(\d+)-(\d+)$")


def clean_name(s):
    return re.sub(r"[^A-Za-z0-9_.+:-]+", "_", s.strip()).strip("_") or "unnamed"


def read_stockholm(path):
    """The alignments in a Stockholm file, each a list of (name, aligned sequence)."""
    alns, seqs, order = [], {}, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("//"):
                if order:
                    alns.append([(n, "".join(seqs[n])) for n in order])
                seqs, order = {}, []
                continue
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != 2:
                continue
            name, chunk = parts
            if name not in seqs:
                seqs[name] = []
                order.append(name)
            seqs[name].append(chunk)
    if order:
        alns.append([(n, "".join(seqs[n])) for n in order])
    return alns


def ungap(s):
    return re.sub(r"[^A-Za-z]", "", s).upper().replace("U", "T")


def nucleic(aln):
    """True when at least 90% of an alignment's residues are A, C, G, T, U or N."""
    res = "".join(re.sub(r"[^A-Za-z]", "", a) for _, a in aln).upper()
    return bool(res) and sum(res.count(c) for c in "ACGTUN") >= 0.9 * len(res)


def sto_files(path):
    if os.path.isfile(path):
        return [path]
    out = []
    for d, dirs, files in os.walk(path):
        dirs.sort()
        out += [os.path.join(d, f) for f in sorted(files)
                if f.endswith((".sto", ".stk")) and not f.startswith("._")]
    return out


def write_msa(fm, ident, aln):
    """One alignment to an open Stockholm file; False when its rows differ in length."""
    rows, names = [], set()
    for k, (n, a) in enumerate(aln, 1):
        a = re.sub(r"[^ACGTRYMKSWHBVDN-]", "N", re.sub(r"[^A-Za-z]", "-", a).upper().replace("U", "T"))
        if n in names:
            n = "%s.%d" % (n, k)
        names.add(n)
        rows.append((n, a))
    if not rows or len({len(a) for _, a in rows}) != 1 or not any(re.search("[A-Z]", a) for _, a in rows):
        return False
    w = max(len(n) for n, _ in rows)
    fm.write("# STOCKHOLM 1.0\n#=GF ID %s\n\n" % ident)
    for n, a in rows:
        fm.write("%-*s %s\n" % (w, n, a))
    fm.write("//\n")
    return True


def cmd_sto(out, specs, msa=None):
    part = out + ".part"
    fm = open(msa + ".part", "w") if msa else None
    bad = 0
    with open(part, "w") as fo:
        for spec in specs:
            if "=" not in spec:
                sys.exit("expected <set>=<path>, got " + spec)
            name, path = spec.split("=", 1)
            files = sto_files(path)
            if not files:
                sys.exit("no alignments under " + path)
            seen = {}  # motif -> its sequences so far (a motif may come in several files)
            skipped = 0  # protein alignments
            for f in files:
                stem = clean_name(os.path.splitext(os.path.basename(f))[0])
                alns = read_stockholm(f)
                for k, aln in enumerate(alns, 1):
                    if not nucleic(aln):
                        skipped += 1
                        continue
                    motif = stem if len(alns) == 1 else "%s:%d" % (stem, k)
                    have = seen.setdefault(motif, set())
                    if fm and not write_msa(fm, "%s|%s" % (name, motif), aln):
                        bad += 1
                    for _, a in aln:
                        s = ungap(a)
                        if len(s) < MIN_LEN or s in have:
                            continue
                        have.add(s)
                        fo.write(">%s|%s|%d\n%s\n" % (name, motif, len(have), s))
            print("%s: %d files, %d motifs, %d sequences, %d protein alignments left out"
                  % (name, len(files), sum(1 for v in seen.values() if v), sum(map(len, seen.values())), skipped))
    os.replace(part, out)
    if fm:
        fm.close()
        os.replace(msa + ".part", msa)
        print("alignments left out of %s (rows of unequal length): %d" % (msa, bad))


def efetch(acc, lo, hi, strand):
    q = urllib.parse.urlencode({"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
                                "seq_start": lo, "seq_stop": hi, "strand": strand,
                                "tool": "research-client"})
    req = urllib.request.Request(EFETCH + "?" + q, headers={"User-Agent": "research-client/1.0"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                text = r.read().decode("ascii", "replace")
            if text.startswith(">"):
                return "".join(text.splitlines()[1:]).upper().replace("U", "T")
            raise ValueError("not FASTA: " + text[:80])
        except (urllib.error.URLError, ValueError, OSError) as e:
            err = e
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("efetch %s:%d-%d failed: %s" % (acc, lo, hi, err))


def read_cache(path):
    """location -> sequence from a cache file of >location records."""
    have, loc = {}, None
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    loc = line[1:].split()[0]
                    have[loc] = ""
                elif loc:
                    have[loc] += line.strip()
    return {k: v for k, v in have.items() if v}


def cmd_coords(out, name, table, pause, msa=None):
    cache = out + ".cache"
    have = read_cache(cache)
    rows = []
    with open(table, encoding="utf-8", errors="replace") as fh:
        next(fh, None)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            m = LOC.match(f[0].strip()) if f else None
            if not m:
                continue
            loc = f[0].strip()
            motif = clean_name(f[1]) if len(f) > 1 else ""
            if motif.lower() in ("", "0", "unnamed"):
                motif = "unnamed_" + clean_name(loc.replace("/", "_"))
            rows.append((loc, m, motif))
    fetched = 0
    with open(cache, "a") as fc:
        for loc, m, motif in rows:
            if loc in have:
                continue
            a, b = int(m.group(2)), int(m.group(3))
            have[loc] = efetch(m.group(1), min(a, b), max(a, b), 2 if a > b else 1)
            fc.write(">%s\n%s\n" % (loc, have[loc]))
            fc.flush()
            fetched += 1
            time.sleep(pause)
    seen, n = set(), {}
    fm = open(msa + ".part", "w") if msa else None
    with open(out + ".part", "w") as fo:
        for loc, m, motif in rows:
            if loc in seen:
                continue
            seen.add(loc)
            n[motif] = n.get(motif, 0) + 1
            fo.write(">%s|%s|%d %s\n%s\n" % (name, motif, n[motif], loc, have[loc]))
            if fm:
                write_msa(fm, "%s|%s|%d" % (name, motif, n[motif]), [(clean_name(loc), have[loc])])
    os.replace(out + ".part", out)
    if fm:
        fm.close()
        os.replace(msa + ".part", msa)
    print("%s: %d locations, %d motifs, %d fetched now" % (name, len(seen), len(n), fetched))


def cmd_rfam(out, cm):
    n = 0
    keep = False
    with open(cm, encoding="ascii") as fh, open(out + ".part", "w") as fo:
        for line in fh:
            if line.startswith("HMMER3/"):
                keep = True
            if not keep:
                continue
            if line.startswith("NAME "):
                line = "NAME  rfam|%s\n" % clean_name(line.split(None, 1)[1])
            elif line.startswith("ALPH "):
                line = "ALPH  DNA\n"
            elif line.startswith("HMM ") and line.split()[1:] == ["A", "C", "G", "U"]:
                line = line.replace(" U ", " T ").replace(" U\n", " T\n")
            fo.write(line)
            if line.startswith("//"):
                keep = False
                n += 1
    os.replace(out + ".part", out)
    print("rfam: %d filter HMMs written to %s" % (n, out))


def main(argv):
    if len(argv) < 3 or argv[0] not in ("sto", "coords", "rfam"):
        sys.exit(__doc__)
    if argv[0] == "rfam":
        if len(argv) != 3:
            sys.exit(__doc__)
        cmd_rfam(argv[1], argv[2])
    elif argv[0] == "sto":
        msa = None
        if "--msa" in argv:
            i = argv.index("--msa")
            msa = argv[i + 1]
            argv = argv[:i] + argv[i + 2:]
        cmd_sto(argv[1], argv[2:], msa)
    else:
        pause, msa = 0.4, None
        if "--sleep" in argv:
            i = argv.index("--sleep")
            pause = float(argv[i + 1])
            argv = argv[:i] + argv[i + 2:]
        if "--msa" in argv:
            i = argv.index("--msa")
            msa = argv[i + 1]
            argv = argv[:i] + argv[i + 2:]
        if len(argv) != 4:
            sys.exit(__doc__)
        cmd_coords(argv[1], argv[2], argv[3], pause, msa)


if __name__ == "__main__":
    main(sys.argv[1:])
