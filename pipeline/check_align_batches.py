#!/usr/bin/env python3
"""Check expand.py's batched cmalign against one cmalign run.

Usage: check_align_batches.py <r.cm> <r.fa> <work dir> [batch size]

Copies the model and sequences into <work dir>, aligns them once with cmalign
and once through expand.align() with BATCH_CLEN set to 0 (so a short model is
batched too) and BATCH to the batch size (default 7), and compares the two
files byte for byte. Then it checks the resume: a run stopped after its second
batch, followed by a full run, must align only the batches the first left
undone, and a third run must align nothing. Prints PASS or FAIL lines and exits
1 on any failure.
"""
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import expand  # noqa: E402


class Stop(Exception):
    pass


def main():
    cm_src, fa_src, work = sys.argv[1:4]
    size = int(sys.argv[4]) if len(sys.argv) > 4 else 7
    os.makedirs(work, exist_ok=True)
    cm, fa = os.path.join(work, "r.cm"), os.path.join(work, "r.fa")
    shutil.copyfile(cm_src, cm)
    shutil.copyfile(fa_src, fa)
    seqs = expand.read_fasta(fa)
    with open(fa, encoding="ascii") as fh:
        if fh.read() != "".join(f">{n}\n{s}\n" for n, s in seqs):
            sys.exit(f"{fa}: not in the form expand.py writes (one line per sequence, RNA, upper case)")
    single = os.path.join(work, "single.sto")
    subprocess.run([expand.CMALIGN, "--cpu", "2", "--mxsize", "4096", "--matchonly", "-o", single,
                    cm, fa], check=True, capture_output=True)
    expand.BATCH_CLEN, expand.BATCH = 0, size
    nb = (len(seqs) + size - 1) // size
    calls = []
    real_run = expand.run

    def counting(cmd, timeout=3600):
        if cmd[0] == expand.CMALIGN:
            calls.append(cmd[-1])
            if limit is not None and len(calls) > limit:
                raise Stop()
        return real_run(cmd, timeout)

    expand.run = counting
    fails = 0

    def report(ok, what):
        nonlocal fails
        fails += not ok
        print(("PASS " if ok else "FAIL ") + what)

    batched = os.path.join(work, "batched.sto")
    limit = None
    got = expand.align(cm, fa, batched, seqs, 2)
    report(got == nb and len(calls) == nb, f"{len(seqs)} sequences in {got} batches, {len(calls)} cmalign runs")
    with open(single, "rb") as a, open(batched, "rb") as b:
        report(a.read() == b.read(), "batched alignment identical to one cmalign run")
    left = sorted(x for x in os.listdir(work) if ".b0" in x or x.endswith(".batches"))
    report(not left, f"batch files removed after the merge{': ' + ', '.join(left) if left else ''}")

    resumed = os.path.join(work, "resumed.sto")
    calls.clear()
    limit = 2
    try:
        expand.align(cm, fa, resumed, seqs, 2)
        report(False, "stopped run raised")
    except Stop:
        pass
    report(not expand.finished(resumed), "stopped run left no finished alignment")
    calls.clear()
    limit = None
    expand.align(cm, fa, resumed, seqs, 2)
    report(len(calls) == nb - 2, f"rerun aligned {len(calls)} batches, expected {nb - 2}")
    with open(single, "rb") as a, open(resumed, "rb") as b:
        report(a.read() == b.read(), "resumed alignment identical to one cmalign run")
    calls.clear()
    expand.align(cm, fa, resumed, seqs, 2)
    report(not calls, f"third run aligned {len(calls)} batches, expected 0 (round key matched)")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
