#!/usr/bin/env python3
"""Widen a segment's homolog set with profile searches, then test covariation.

Usage: expand.py [--evalue 1e-5] [--per-genome 3] [--max-seqs 400] [--rounds 2]
                 [--cpu 2] [--fold auto|always|never] [--budget SECONDS]
                 [--out NAME] [--Z MB] [--start aln|cdsctl] [--gate GENERA]
                 <query dir> <db.fa> <tax.tsv> <segment id> [...]

No step before the final test uses an RNA structure, so the aligner cannot
create the covariation that is then measured. Round 1 builds a structure-free
model (cmbuild --noss) from the segment's MAFFT alignment, aln/<id>.sto (made
from seg/<id>.fa here when the all-pairs pass has not reached it); later rounds
build theirs from the last round's alignment with --hand, keeping its columns. Each
round searches the IGR database with the model's profile HMM (cmsearch
--hmmonly, which needs no cmcalibrate), keeps the best --per-genome hits per
genome and --max-seqs in all, drops identical sequences, and aligns the rest to
the model with cmalign --matchonly (no insert columns). The next round builds
its model from that alignment. Each round's alignment gets the all-pairs test
(R-scape, no structure). The last one also gets CaCoFold, for a structure and
a power estimate: always, never, or with --fold auto (the default) when the
all-pairs test finds a significant pair. <tax.tsv> maps accession to GTDB
taxonomy. The database needs an esl-sfetch index; its names are
<accession>|<contig>|<start>-<end> (igr_db.py).

--Z sets the search space for E-values (cmsearch -Z, in Mb), so a small
database (the coding-window controls' gene families, cds_family.py) gets the
same thresholds as the IGR database. --start cdsctl takes the starting
alignment from cdsctl/aln instead of aln. --gate N stops after a round whose
hits span fewer than N genera: a homolog set confined to one genus has too
little variation to show covariation, and on the recall genome a second round
never widened such a set beyond two genera.

Writes <query dir>/<NAME>/<id>/r<k>.{cm,tbl,fa,sto,plain.out}, and
<query dir>/<NAME>/<id>.json with one summary per round. NAME defaults to exp.
A model longer than BATCH_CLEN is aligned BATCH sequences at a time, and a
later run reuses finished batches (see align()). cmalign gets at most as many
threads as memory holds (align_threads()).
Finished segments are skipped, and no new segment starts after --budget. Each
segment is claimed with <id>.json.lock, so runs can share a list. When a tool is
killed or runs out of memory, the segment gets no summary and expand.py exits
with status 3, so a later run redoes it (see Killed).
"""
import fcntl
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import align_segments  # noqa: E402
import rscape_run  # noqa: E402

ENV = os.environ.get("RNA_FOLDS_TOOLS", "")
STALE = 3 * 3600  # an unflocked lock older than this is not trusted (pid reuse)
CMBUILD, CMSEARCH, CMALIGN, SFETCH = (os.path.join(ENV, x) for x in
                                      ("cmbuild", "cmsearch", "cmalign", "esl-sfetch"))
RANKS = (("genera", "g__"), ("families", "f__"), ("orders", "o__"), ("classes", "c__"),
         ("phyla", "p__"))
KEEP = ("status", "nseq", "alen", "avgid", "sig_all", "sig_short", "stacked", "pairs")
FOLD_KEEP = ("status", "sig_bp", "sig_all", "bp", "expected", "helices_2bp", "min_helix_e",
             "stacked", "pairs", "ss")
# CaCoFold's time grows about with the cube of the alignment length. On the
# yield run, alignments of 1,550 and 1,838 columns (R-scape's count after its
# gap filter) were still folding after 13 minutes and were cut off at every
# chunk's end, which held up their group's wave; 955 columns (a 23S rRNA
# segment) finished. Longer alignments get the all-pairs test only, and a fold
# that runs past FOLD_TIMEOUT seconds is recorded as status "timeout".
FOLD_MAX_ALEN = 1200
FOLD_TIMEOUT = 600
# cmalign aligns each sequence on its own, and with --matchonly every row has
# the model's consensus columns and no others, so aligning the sequences in
# batches and merging the batches with esl-alimerge gives the same file: byte
# for byte on a finished 29-sequence segment in 5 batches (LOG.md, 2026-12-01).
# One cmalign run on a long model outlasts a 29-minute chunk. y24's 854-nt
# segment aligned 187 sequences in 14 minutes at 6 threads, and its second
# round has 340. Every chunk killed the run, and the next started the round
# over. So a model with more than BATCH_CLEN consensus positions is aligned
# BATCH sequences at a time. Each finished batch and each merged round keeps a
# key: the model without its DATE and COM lines (the rest of a rebuilt model is
# identical), the sequences and the cmalign options other than --cpu, which
# does not change the result. A later run skips any alignment whose key matches.
BATCH_CLEN = 600
BATCH = 30
ALIMERGE = os.path.join(ENV, "esl-alimerge")
# cmalign --mxsize, in MB: the most one thread's DP matrices may take, so N
# threads can take N times as much. On 2026-12-01, y24's 854-nt segment at 6
# threads filled a 15.6 GB machine (the x86_64 one) and most of its swap.
MXSIZE = 4096
# What a tool prints when it cannot get memory: Easel's "malloc of size N
# failed" and "Memory allocation failure", Infernal's "out of memory", and the
# C library's ENOMEM text.
NO_MEMORY = re.compile(r"out of memory|allocation fail|cannot allocate memory|"
                       r"alloc (?:of|for) size \d+ failed", re.I)
TOLD = set()


class Killed(Exception):
    """A tool was killed by a signal (the kernel's out-of-memory killer among
    them) or ran out of memory. That is a fault of the machine, not a result:
    recorded as a status, it would count the segment as expanded. main() writes
    nothing for the segment and exits with status 3."""


def run(cmd, timeout=3600):
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if p.returncode < 0 or (p.returncode and NO_MEMORY.search(p.stderr)):
        raise Killed(f"{os.path.basename(cmd[0])} exit {p.returncode}: {p.stderr[-300:]}")
    if p.returncode != 0:
        raise RuntimeError(f"{os.path.basename(cmd[0])} exit {p.returncode}: {p.stderr[-600:]}")
    return p


def spare_mb():
    """Memory a new job can take, in MB: Linux's MemAvailable less 2 GB, or,
    without /proc/meminfo (macOS), three quarters of physical memory."""
    try:
        with open("/proc/meminfo", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) // 1024 - 2048
    except OSError:
        pass
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") // (1 << 20) * 3 // 4


def align_threads(cpu):
    """cmalign's thread count: cpu, lowered so that MXSIZE MB a thread fits in
    spare_mb(). Infernal's results do not depend on the thread count."""
    spare = spare_mb()
    fit = max(1, spare // MXSIZE)
    if fit >= cpu:
        return cpu
    if (cpu, fit) not in TOLD:
        TOLD.add((cpu, fit))
        print(f"cmalign: --cpu {cpu} lowered to {fit}: {spare} MB to spare, up to {MXSIZE} MB "
              "a thread", file=sys.stderr, flush=True)
    return fit


def rscape(sto, wdir, mode, **kw):
    """rscape_run.run_one, raising Killed when R-scape died of a signal or ran
    out of memory (run_one keeps its stderr in <name>.<mode>.err)."""
    res = rscape_run.run_one(sto, wdir, mode, rscape_run.RSCAPE, **kw)
    status = str(res.get("status", ""))
    if status.startswith("exit-"):
        raise Killed(f"R-scape {mode} {status}")
    if status.startswith("exit"):
        try:
            with open(os.path.join(wdir, f"{res.get('name')}.{mode}.err"), encoding="utf-8",
                      errors="replace") as fh:
                err = fh.read()
        except OSError:
            err = ""
        if NO_MEMORY.search(err):
            raise Killed(f"R-scape {mode} {status}: out of memory")
    return res


def finished(sto):
    """True when a Stockholm file ends with its // line. cmalign writes its
    output when it is done, so a killed run leaves the file empty."""
    try:
        with open(sto, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 3))
            return fh.read() == b"//\n"
    except OSError:
        return False


def keyed(path, key):
    """True when <path> is a finished alignment and <path>.key holds <key>."""
    try:
        with open(path + ".key", encoding="ascii") as fh:
            return fh.read().strip() == key and finished(path)
    except OSError:
        return False


def align(cm, fa, sto, seqs, cpu):
    """cmalign the sequences in <fa> (seqs, as written there) to <cm>, writing
    <sto>. A model longer than BATCH_CLEN goes in batches of BATCH sequences
    (see BATCH_CLEN), keyed so that a later run reuses them. Returns the number
    of batches: 0 when one cmalign run did it."""
    args = ["--mxsize", str(MXSIZE), "--matchonly"]
    with open(cm, encoding="ascii") as fh:
        clen = next((int(ln.split()[1]) for ln in fh if ln.startswith("CLEN")), 0)
    if clen <= BATCH_CLEN or len(seqs) <= BATCH:
        run([CMALIGN, "--cpu", str(align_threads(cpu))] + args + ["-o", sto, cm, fa])
        return 0
    with open(cm, "rb") as fh:
        model = b"".join(ln for ln in fh if not ln.startswith((b"DATE", b"COM")))

    def key(chunk):
        body = "".join(f">{n}\n{s}\n" for n, s in chunk).encode("ascii")
        return body, hashlib.sha256(b"\0".join([model, body, " ".join(args).encode()])).hexdigest()

    nb = (len(seqs) + BATCH - 1) // BATCH
    whole = key(seqs)[1]
    if keyed(sto, whole):
        return nb
    stem, parts = sto[:-len(".sto")], []
    for b in range(nb):
        bfa, bsto = f"{stem}.b{b:03d}.fa", f"{stem}.b{b:03d}.sto"
        body, k = key(seqs[b * BATCH:(b + 1) * BATCH])
        if not keyed(bsto, k):
            with open(bfa, "wb") as fh:
                fh.write(body)
            run([CMALIGN, "--cpu", str(align_threads(cpu))] + args + ["-o", bsto + ".tmp", cm, bfa])
            os.replace(bsto + ".tmp", bsto)
            with open(bsto + ".key", "w", encoding="ascii") as fh:
                fh.write(k + "\n")
        parts.append(bsto)
    lst = stem + ".batches"
    with open(lst, "w", encoding="ascii") as fh:
        fh.write("".join(p + "\n" for p in parts))
    run([ALIMERGE, "--rna", "-o", sto + ".tmp", "--list", lst])
    os.replace(sto + ".tmp", sto)
    with open(sto + ".key", "w", encoding="ascii") as fh:
        fh.write(whole + "\n")
    for p in parts:
        for x in (p, p + ".key", p[:-len(".sto")] + ".fa"):
            if os.path.exists(x):
                os.remove(x)
    os.remove(lst)
    return nb


def read_hits(path, evalue):
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 16 or float(f[15]) > evalue:
                continue
            out.append({"target": f[0], "from": int(f[7]), "to": int(f[8]), "strand": f[9],
                        "score": float(f[14]), "e": float(f[15])})
    out.sort(key=lambda h: (h["e"], -h["score"]))
    return out


def lineages(accs, tax):
    res = {}
    for rank, pre in RANKS:
        vals = set()
        for a in accs:
            v = next((x for x in tax.get(a, "").split(";") if x.startswith(pre)), "")
            vals.add(v if len(v) > 3 else f"{pre}?{a}")   # unnamed taxon: count per genome
        res[rank] = len(vals)
    return res


def read_fasta(path):
    recs, name = [], None
    with open(path, encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                recs.append([name, []])
            elif name:
                recs[-1][1].append(line.strip())
    return [(n, "".join(s).upper().replace("T", "U")) for n, s in recs]


def one_round(k, prev, wdir, db, tax, opts):
    t0 = time.time()
    cm, tbl, fa, sto = (os.path.join(wdir, f"r{k}.{x}") for x in ("cm", "tbl", "fa", "sto"))
    rs = {"round": k}
    # From round 2 on, the input is cmalign output, whose columns are all match
    # columns of the last model (RF line). --hand keeps them; the default column
    # choice can fail there ("parsetree doesn't end with an END_E state").
    # Round 1 builds from the MAFFT alignment; on about 3% of yield segments the
    # default priors hit the same END_E error, and the Infernal 1.0 priors
    # (--noh3pri) build the model; rs["cmbuild"] records that fallback.
    build = [CMBUILD, "-F", "--noss"] + (["--hand"] if k > 1 else []) + ["-n", f"r{k}"]
    try:
        run(build + [cm, prev])
    except RuntimeError as exc:
        if "END_E" not in str(exc):
            raise
        run(build + ["--noh3pri", cm, prev])
        rs["cmbuild"] = "noh3pri"
    z = ["-Z", str(opts["--Z"])] if opts["--Z"] else []
    run([CMSEARCH, "--hmmonly", "--cpu", str(opts["--cpu"]), "-E", str(opts["--evalue"] * 10)]
        + z + ["--noali", "--tblout", tbl, "-o", os.devnull, cm, db])
    rs["search_s"] = round(time.time() - t0, 1)
    hits = read_hits(tbl, opts["--evalue"])
    per, kept = defaultdict(int), []
    for h in hits:
        asm = h["target"].split("|")[0]
        if per[asm] < opts["--per-genome"] and len(kept) < opts["--max-seqs"]:
            per[asm] += 1
            kept.append(h)
    coords = os.path.join(wdir, f"r{k}.coords")
    with open(coords, "w", encoding="ascii") as fh:
        for h in kept:
            fh.write(f"{h['target']}/{h['from']}-{h['to']} {h['from']} {h['to']} {h['target']}\n")
    raw = fa + ".raw"
    with open(raw, "w", encoding="ascii") as out:
        p = subprocess.run([SFETCH, "-Cf", db, coords], stdout=out, stderr=subprocess.PIPE,
                           text=True)
    if p.returncode < 0:
        raise Killed(f"esl-sfetch exit {p.returncode}")
    if p.returncode != 0:
        raise RuntimeError(f"esl-sfetch exit {p.returncode}: {p.stderr[-400:]}")
    seen, uniq, genomes = set(), [], set()
    for name, seq in read_fasta(raw):
        if seq not in seen:
            seen.add(seq)
            uniq.append((name, seq))
            genomes.add(name.split("|")[0])
    os.remove(raw)
    with open(fa, "w", encoding="ascii") as out:
        for name, seq in uniq:
            out.write(f">{name}\n{seq}\n")
    rs.update(hits=len(hits), kept=len(kept), unique=len(uniq), genomes=len(genomes))
    rs.update(lineages(genomes, tax))
    if len(uniq) < 5:
        rs["status"] = "few hits"
        return rs, None
    nb = align(cm, fa, sto, uniq, opts["--cpu"])
    if nb:
        rs["batches"] = nb
    res = rscape(sto, wdir, "plain")
    rs.update({key: res.get(key, "") for key in KEEP})
    rs["seconds"] = round(time.time() - t0, 1)
    return rs, sto


def one(qdir, db, tax, seg, opts):
    wdir = os.path.join(qdir, opts["--out"], seg)
    os.makedirs(wdir, exist_ok=True)
    base = qdir if opts["--start"] == "aln" else os.path.join(qdir, "cdsctl")
    prev = os.path.join(base, "aln", seg + ".sto")
    summary = {"segment": seg, "rounds": [], "opts": {k: v for k, v in opts.items()
                                                      if k not in ("--budget",)}}
    fa = os.path.join(base, "seg", seg + ".fa")
    if not os.path.exists(prev) and os.path.exists(fa):
        os.makedirs(os.path.join(base, "aln"), exist_ok=True)
        st = align_segments.align(fa, os.path.join(base, "aln", seg + ".afa"), prev)
        if ":-" in st[0]:                     # e.g. "mafft:-9", killed by a signal
            raise Killed(f"start alignment {st[0]}")
        if st[0] != "ok":
            summary["status"] = f"start alignment {st[0]}"
            return summary
    if not os.path.exists(prev):
        summary["status"] = "no alignment"
        return summary
    last_sto = None
    try:
        for k in range(1, opts["--rounds"] + 1):
            rs, sto = one_round(k, prev, wdir, db, tax, opts)
            summary["rounds"].append(rs)
            if sto is None or rs.get("status") != "ok":
                break
            last_sto = prev = sto
            if opts["--gate"] and int(rs.get("genera") or 0) < opts["--gate"]:
                rs["gated"] = True
                break
        last = summary["rounds"][-1]
        want = opts["--fold"] == "always" or (
            opts["--fold"] == "auto" and int(last.get("sig_all") or 0) > 0)
        alen = int(last.get("alen") or 0)
        if last_sto and want and alen > FOLD_MAX_ALEN:
            summary["fold"] = {"status": f"skipped: {alen} columns"}
        elif last_sto and want:
            fdir = os.path.join(wdir, "fold")
            os.makedirs(fdir, exist_ok=True)
            fres = rscape(last_sto, fdir, "fold", timeout=FOLD_TIMEOUT)
            summary["fold"] = {key: fres.get(key, "") for key in FOLD_KEEP}
        summary["status"] = "ok" if last_sto else "no alignment made"
    except (RuntimeError, OSError, ValueError, subprocess.TimeoutExpired) as exc:
        summary["status"] = f"error: {str(exc)[:300]}"
    return summary


def claim(path):
    """Claim a segment for this process: an exclusive flock on its lock file,
    held until release(). The kernel drops a flock when its process exits,
    however it exits, so a run killed at its deadline leaves nothing to take
    over. The lock used to be the file alone, holding its run's pid, and a lock
    whose pid had died was taken over by removing and recreating the file: three
    runs that started together on a list headed by such a lock could each remove
    the file another had just made, and all expand the same segment (in y23 all
    three spent a 29-minute chunk on one segment), and every run but the first
    to finish then failed at removing the lock and dropped the rest of its list.
    The pid is still written, and a file whose pid is a live run that holds no
    flock (an expand.py from before this change) is still respected while it is
    younger than STALE seconds. Returns the open descriptor, or None."""
    fd = os.open(path, os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        os.close(fd)
        return None
    try:
        pid = int(os.pread(fd, 32, 0).decode("ascii", "replace").strip() or 0)
    except ValueError:
        pid = 0
    if pid and pid != os.getpid() and time.time() - os.fstat(fd).st_mtime < STALE:
        try:
            os.kill(pid, 0)
            os.close(fd)                      # an older run holds it without a flock
            return None
        except ProcessLookupError:
            pass                              # that run died
        except PermissionError:
            os.close(fd)
            return None
    os.ftruncate(fd, 0)
    os.pwrite(fd, str(os.getpid()).encode(), 0)
    return fd


def release(path, fd):
    try:
        os.remove(path)
    except FileNotFoundError:
        pass
    os.close(fd)


def main():
    argv = sys.argv[1:]
    opts = {"--evalue": 1e-5, "--per-genome": 3, "--max-seqs": 400, "--rounds": 2, "--cpu": 2,
            "--fold": "auto", "--budget": 0.0, "--out": "exp", "--Z": 0.0, "--start": "aln",
            "--gate": 0}
    pos = []
    while argv:
        x = argv.pop(0)
        if x in opts:
            opts[x] = type(opts[x])(argv.pop(0))
        elif x.startswith("--"):
            raise SystemExit(f"unknown option {x}")
        else:
            pos.append(x)
    qdir, db, taxf = pos[:3]
    tax = {}
    with open(taxf, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                tax[f[0]] = f[1]
    os.makedirs(os.path.join(qdir, opts["--out"]), exist_ok=True)
    t0 = time.time()
    for seg in pos[3:]:
        out = os.path.join(qdir, opts["--out"], seg + ".json")
        if os.path.exists(out):
            continue
        if opts["--budget"] and time.time() - t0 > opts["--budget"]:
            print("budget reached", file=sys.stderr, flush=True)
            break
        lock = out + ".lock"
        fd = claim(lock)
        if fd is None:
            continue
        try:
            if os.path.exists(out):           # finished while we were claiming
                continue
            try:
                s = one(qdir, db, tax, seg, opts)
            except Killed as exc:
                print(f"{seg}: not finished, nothing written: {exc}", file=sys.stderr, flush=True)
                sys.exit(3)
            with open(out + ".part.%d" % os.getpid(), "w", encoding="utf-8") as fh:
                json.dump(s, fh)
            os.replace(out + ".part.%d" % os.getpid(), out)
        finally:
            release(lock, fd)
        parts = []
        for r in s["rounds"]:
            parts.append(f"r{r['round']}: {r.get('unique')} seqs, {r.get('genera')} genera, "
                         f"{r.get('phyla')} phyla, sig {r.get('sig_all')}")
        fold = s.get("fold")
        if fold:
            parts.append(f"fold: sig_bp {fold.get('sig_bp')} of {fold.get('bp')}, expected "
                         f"{fold.get('expected')}")
        print(f"{seg}: {s['status']}; " + "; ".join(parts), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
