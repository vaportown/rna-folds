#!/usr/bin/env python3
"""Check expand.py's handling of machine faults.

Usage: check_expand_faults.py <new work dir>

A tool killed by a signal or out of memory must leave its segment unfinished
(expand.py exits 3 and writes no JSON, and its lock is released); an ordinary
tool error, including cmalign's --mxsize limit, is still recorded; cmalign's
thread count fits spare memory; the batch keys' option string is unchanged.
Fake tools stand in for cmbuild, MAFFT and R-scape, so nothing heavy runs.
Prints PASS or FAIL lines and exits 1 on any failure.
"""
import json
import os
import subprocess
import sys

TMP = sys.argv[1]
PIPE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(TMP)
sys.path.insert(0, PIPE)
import expand  # noqa: E402
import rscape_run  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        fails.append(name)


def fake(name, body):
    path = os.path.join(TMP, name)
    with open(path, "w", encoding="ascii") as fh:
        fh.write("#!/bin/sh\n" + body + "\n")
    os.chmod(path, 0o755)
    return path


KILL = fake("kill9", "kill -9 $$")
OOM = fake("oom", "echo 'Error: out of memory' >&2; exit 1")
MALLOC = fake("malloc", "echo 'Fatal exception (source file esl_msa.c, line 9):' >&2; "
              "echo 'malloc of size 524288 failed' >&2; exit 1")
MXSIZE = fake("mxsize", "echo 'Error: HMM banded std DP mxes need 5000.0>4096.0 Mb limit "
              "(HMM mxes need an extra 10.0 Mb). Use --mxsize, --maxtau or --tau.' >&2; exit 1")
PLAIN = fake("plain", "echo 'Error: something about the input' >&2; exit 1")

# 1. run()
for label, tool, want in [("signal", KILL, "Killed"), ("out of memory", OOM, "Killed"),
                          ("malloc failed", MALLOC, "Killed"), ("--mxsize limit", MXSIZE, "RuntimeError"),
                          ("ordinary error", PLAIN, "RuntimeError")]:
    try:
        expand.run([tool])
        got = "none"
    except expand.Killed:
        got = "Killed"
    except RuntimeError:
        got = "RuntimeError"
    check(f"run: {label} -> {want}", got == want, got)
try:
    expand.run(["/usr/bin/true"])
    check("run: success", True)
except Exception as exc:  # noqa: BLE001
    check("run: success", False, repr(exc))

# 2. align_threads()
real = expand.spare_mb
expand.spare_mb = lambda: 12902
check("threads: 12902 MB spare, 6 asked -> 3", expand.align_threads(6) == 3)
check("threads: 12902 MB spare, 2 asked -> 2", expand.align_threads(2) == 2)
expand.spare_mb = lambda: 1000
check("threads: 1000 MB spare -> 1", expand.align_threads(6) == 1)
expand.spare_mb = real
check("threads: this machine", True, f"{real()} MB spare -> {expand.align_threads(6)} of 6")

# 3. the batch keys hash this option string; it must not change
check("batch key options unchanged",
      " ".join(["--mxsize", str(expand.MXSIZE), "--matchonly"]) == "--mxsize 4096 --matchonly")

# 4. rscape()
sto = os.path.join(TMP, "t.sto")
with open(sto, "w", encoding="ascii") as fh:
    fh.write("# STOCKHOLM 1.0\n\ns1 ACGU\ns2 ACGU\n//\n")
for label, tool, want in [("signal", KILL, "Killed"), ("malloc failed", MALLOC, "Killed"),
                          ("ordinary error", PLAIN, "exit1")]:
    rscape_run.RSCAPE = tool
    wdir = os.path.join(TMP, "rscape-" + label.replace(" ", "-"))
    os.makedirs(wdir)
    try:
        got = expand.rscape(sto, wdir, "plain").get("status")
    except expand.Killed:
        got = "Killed"
    check(f"rscape: {label} -> {want}", got == want, got)

# 5. main(), end to end, with a fake cmbuild or MAFFT
DRIVER = r"""
import sys
sys.path.insert(0, sys.argv[1])
import expand, align_segments
which, tool = sys.argv[2], sys.argv[3]
if which == "cmbuild":
    expand.CMBUILD = tool
else:
    align_segments.MAFFT = tool
sys.argv = ["expand.py", "--out", "exp_t", "--cpu", "6"] + sys.argv[4:]
expand.main()
"""
SEG = "q00001_1000_1999"
for label, which, tool, want_rc, want_json in [
        ("cmbuild killed", "cmbuild", KILL, 3, None),
        ("cmbuild out of memory", "cmbuild", OOM, 3, None),
        ("cmbuild ordinary error", "cmbuild", PLAIN, 0, "error:"),
        ("MAFFT killed", "mafft", KILL, 3, None)]:
    q = os.path.join(TMP, "q-" + label.replace(" ", "-"))
    if which == "cmbuild":
        os.makedirs(os.path.join(q, "aln"))
        with open(os.path.join(q, "aln", SEG + ".sto"), "w", encoding="ascii") as fh:
            fh.write("# STOCKHOLM 1.0\n\ns1 ACGU\ns2 ACGU\n//\n")
    else:
        os.makedirs(os.path.join(q, "seg"))
        with open(os.path.join(q, "seg", SEG + ".fa"), "w", encoding="ascii") as fh:
            fh.write(">s1\nACGU\n>s2\nACGU\n")
    tax = os.path.join(q, "tax.tsv")
    open(tax, "w").close()
    p = subprocess.run([sys.executable, "-I", "-c", DRIVER, PIPE, which, tool, q,
                        os.path.join(q, "no.db"), tax, SEG], capture_output=True, text=True)
    out = os.path.join(q, "exp_t", SEG + ".json")
    status = None
    if os.path.exists(out):
        with open(out, encoding="utf-8") as fh:
            status = json.load(fh).get("status", "")
    lock_left = os.path.exists(out + ".lock")
    ok = (p.returncode == want_rc and not lock_left
          and (status is None if want_json is None else str(status).startswith(want_json)))
    check(f"main: {label} -> exit {want_rc}, " + ("no JSON" if want_json is None else "JSON 'error: ...'"),
          ok, f"exit {p.returncode}, json status {status!r}, lock left {lock_left}, "
          f"stderr {p.stderr.strip().splitlines()[-1][:120] if p.stderr.strip() else ''!r}")

print(f"{len(fails)} failed" if fails else "all passed")
sys.exit(1 if fails else 0)
