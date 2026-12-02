#!/usr/bin/env python3
"""Check this tree for strings that must not be published.

Usage: python3 tools/check_public.py [ROOT]

ROOT defaults to the repository root. Every file is read (binary files as
Latin-1) and checked for:

  - private names, user names, machine names and internal tool names. They are
    stored here only as truncated SHA-256 hashes of the lower-cased word, so
    this file does not spell them;
  - home, temporary and user paths (patterns built from parts);
  - e-mail addresses and IPv4 addresses.

In binary files (fonts, PDFs) the two- and three-letter words are not
checked, because random bytes spell them. The CMfinder version number is
allowed although it looks like an IPv4 address.

Stockholm posterior-probability lines (#=GR <seq> PP ...) are skipped, because
their digits and dots look like IP addresses.

Exit status: 0 when nothing is found, 1 otherwise. Hits are printed as
path:line: kind, without the matched text.
"""
import hashlib
import os
import re
import sys

# sha256(word.lower())[:16] -> label. Short words match whole tokens only;
# longer ones also match as parts of tokens split on - . _
WHOLE_ONLY = {
    "3f14db6ed20043e8": "user name (2 letters)",
    "cf04119a706e2c45": "internal tool (2 letters)",
    "5acec090ac1a17ef": "internal tool (3 letters)",
}
ANY_PART = {
    "9aeac79a34c5f8e1": "personal name",
    "6f8afcf9324bf18b": "user name",
    "7b54ff989f4441f1": "user name",
    "ab1d31c150168e92": "user name",
    "303d6cdbddf8af5f": "user name",
    "7984d0c9d5f2ba0a": "machine name",
    "75c2173d0a010cb3": "machine name",
    "76a5cfdc8da51607": "machine name",
    "8ae12cb35a533a54": "internal tool",
    "43ec6e08ca2da27e": "internal tool",
    "57fa7762c7885b85": "internal tool",
    "adb519257aeb1f37": "session tool",
    "5eec0dc419aa8337": "machine description",
    "14aa8adcd2b0cf93": "private repository",
    "e68477a616a057ac": "private repository",
    "7116ddcd377b6e00": "private site",
    "dca3d101447ca58a": "viral family word",
    "8988f59f081d2580": "local install path",
}

_s = "/"
PATTERNS = [
    ("home path", re.compile(re.escape(_s + "Us" + "ers" + _s))),
    ("home path", re.compile(re.escape(_s + "ho" + "me" + _s))),
    ("temp path", re.compile(re.escape(_s + "pri" + "vate" + _s + "tmp"))),
    ("user path", re.compile(re.escape(_s + "ag" + "ent") + r"\b")),
    ("machine name", re.compile(r"(?i)\b" + "h" + "ra" + r"[0-9]\b")),
    ("viral family word", re.compile("Co" + "V")),
    ("e-mail address", re.compile(r"[A-Za-z0-9._%+-]+" + "@" + r"[A-Za-z0-9-]+\.[A-Za-z0-9.-]+")),
    ("IPv4 address", re.compile(r"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])")),
]
# Dotted version numbers that look like IPv4 addresses.
VERSION_OK = {"0.4.1.9"}  # CMfinder 0.4.1.9
PP_LINE = re.compile(r"^#=GR\s+\S+\s+PP\s")
TOKEN = re.compile(r"[A-Za-z0-9_.\-]+")
SPLIT = re.compile(r"[-._]+")
SKIP_DIRS = {".git"}
# Licence texts of third parties are checked too; e-mail addresses in them
# are the licensors' own and are allowed in these files only.
EMAIL_OK = {"docs/assets/fonts/GUST-FONT-LICENSE.TXT", "docs/assets/fonts/README-Latin-Modern.TXT",
            "docs/assets/fonts/LPPL-1.3c.txt", "LICENSE-CC-BY-4.0"}


def digest(word):
    return hashlib.sha256(word.lower().encode()).hexdigest()[:16]


def check_line(line, binary=False):
    kinds = []
    for tok in TOKEN.findall(line):
        d = digest(tok.strip("."))
        if d in WHOLE_ONLY and not binary:
            kinds.append(WHOLE_ONLY[d])
        if d in ANY_PART:
            kinds.append(ANY_PART[d])
        for part in SPLIT.split(tok):
            if part and part != tok.strip("."):
                dp = digest(part)
                if dp in ANY_PART:
                    kinds.append(ANY_PART[dp])
    for kind, rx in PATTERNS:
        found = rx.findall(line)
        if kind == "IPv4 address":
            found = [f for f in found if f not in VERSION_OK]
        if found:
            kinds.append(kind)
    return kinds


def main():
    root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else
                           os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    hits = 0
    files = 0
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for name in sorted(filenames):
            path = os.path.join(dirpath, name)
            rel = os.path.relpath(path, root)
            files += 1
            for kind in check_line(rel):
                print(f"{rel}:0: {kind} (in the file name)")
                hits += 1
            with open(path, "rb") as fh:
                raw = fh.read()
            binary = b"\0" in raw
            text = raw.decode("latin-1")
            for n, line in enumerate(text.split("\n"), 1):
                if PP_LINE.match(line):
                    continue
                for kind in check_line(line, binary):
                    if kind == "e-mail address" and rel in EMAIL_OK:
                        continue
                    print(f"{rel}:{n}: {kind}")
                    hits += 1
    print(f"checked {files} files: {hits} hit(s)")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main())
