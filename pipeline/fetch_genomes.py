#!/usr/bin/env python3
"""Fetch genome FASTA files from NCBI into a shared store.

Usage: fetch_genomes.py [--budget SECONDS] [--min-free-gb 15] <store dir> <tmp root>
                       <accession list> [...]
       fetch_genomes.py --nuccore <store dir> <NC accession> [...]

Each Datasets zip lands in its own new, empty directory under <tmp root>; only
members named ncbi_dataset/data/<accession>/<...>_genomic.fna are read, and
each is re-written as <store>/<accession>.fna.gz. Zips are deleted after use.
No batch starts while the store's disk has less than --min-free-gb GiB free.
"""
import gzip
import os
import shutil
import sys
import tempfile
import time
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ncbi  # noqa: E402

BATCH = 20


def have(store, acc):
    return os.path.exists(os.path.join(store, acc + ".fna.gz"))


def fetch_batch(store, tmp_root, accs):
    work = tempfile.mkdtemp(prefix="ds-", dir=tmp_root)
    zpath = os.path.join(work, "batch.zip")
    n = ncbi.datasets_download(accs, zpath)
    got = set()
    with zipfile.ZipFile(zpath) as z:
        for info in z.infolist():
            parts = info.filename.split("/")
            if (len(parts) == 4 and parts[0] == "ncbi_dataset" and parts[1] == "data"
                    and parts[2] in accs and parts[3].endswith("_genomic.fna")
                    and ".." not in parts):
                acc = parts[2]
                dest = os.path.join(store, acc + ".fna.gz")
                with z.open(info) as src, gzip.open(dest + ".part", "wb", 6) as dst:
                    shutil.copyfileobj(src, dst, 1 << 20)
                os.replace(dest + ".part", dest)
                got.add(acc)
    shutil.rmtree(work)
    return n, got


def main():
    if sys.argv[1] == "--nuccore":
        store, accs = sys.argv[2], sys.argv[3:]
        os.makedirs(store, exist_ok=True)
        for acc in accs:
            dest = os.path.join(store, acc + ".fna.gz")
            if os.path.exists(dest):
                continue
            fa = ncbi.eutil("efetch", db="nuccore", id=acc, rettype="fasta", retmode="text")
            if not fa.startswith(b">"):
                raise SystemExit(f"{acc}: not FASTA")
            with gzip.open(dest + ".part", "wb", 6) as fh:
                fh.write(fa)
            os.replace(dest + ".part", dest)
            print(acc, len(fa), "bytes", file=sys.stderr)
        return
    argv = sys.argv[1:]
    budget, min_free = None, 15.0
    while argv and argv[0] in ("--budget", "--min-free-gb"):
        if argv[0] == "--budget":
            budget = float(argv[1])
        else:
            min_free = float(argv[1])
        argv = argv[2:]
    t0 = time.time()
    store, tmp_root, lists = argv[0], argv[1], argv[2:]
    os.makedirs(store, exist_ok=True)
    os.makedirs(tmp_root, exist_ok=True)
    want = []
    for lp in lists:
        with open(lp, encoding="utf-8") as fh:
            for line in fh:
                a = line.split("\t")[0].strip()
                if a and a != "accession" and a not in want and not have(store, a):
                    want.append(a)
    print(f"{len(want)} genomes to fetch", file=sys.stderr)
    missing = []
    for i in range(0, len(want), BATCH):
        if budget and time.time() - t0 > budget:
            left = len(want) - i
            print(f"budget reached; {left} genomes left for the next run", file=sys.stderr)
            return
        free = shutil.disk_usage(store).free / 2**30
        if free < min_free:
            print(f"only {free:.1f} GiB free; stopping with {len(want) - i} genomes left",
                  file=sys.stderr)
            return
        accs = want[i:i + BATCH]
        try:
            n, got = fetch_batch(store, tmp_root, accs)
        except Exception as e:  # noqa: BLE001
            print(f"batch {i // BATCH}: failed: {e}", file=sys.stderr)
            missing += accs
            continue
        miss = [a for a in accs if a not in got]
        missing += miss
        print(f"batch {i // BATCH}: {n / 1e6:.1f} MB, {len(got)} genomes, {len(miss)} missing",
              file=sys.stderr, flush=True)
    if missing:
        print("missing:", " ".join(missing), file=sys.stderr)


if __name__ == "__main__":
    main()
