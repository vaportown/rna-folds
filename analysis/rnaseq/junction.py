#!/usr/bin/env python3
"""Coverage across the atpB-atpE junction, for single-end reads of fixed length.

Usage: junction.py <strain> <cov.tsv> [<cov.tsv> ...]   (runs of one strain are summed)

Strain landmarks come from profile.py. In these runs every read has the same
length and none reaches an adapter, so a read's 3' end is not an RNA end. Only
two things are read here:
  - coverage on the RNA's strand (an RNA 3' end shows as a drop to the right of
    it, an RNA 5' end as the point where coverage starts to climb);
  - read 5' ends on the antisense strand (cDNA priming sites, which lie inside
    an RNA fragment and so never beyond the RNA's 3' end).
Prints 5-nt bins from 30 nt before atpB's last base to 40 nt after atpE's start
codon (mean coverage as a share of atpE's, and priming sites), then the lowest
5-nt bin between the two genes.
"""
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from profile import STRAINS, load  # noqa: E402


def main():
    strain, paths = sys.argv[1], sys.argv[2:]
    b_end, h0, h1, sd, s0, e1 = STRAINS[strain]
    d, _ = load(paths)
    plus = sum(d[p][0] for p in range(s0, e1 + 1))
    minus = sum(d[p][1] for p in range(s0, e1 + 1))
    sense = 0 if plus >= minus else 1
    stranded = max(plus, minus) / max(1, plus + minus) >= 0.8
    cov = {p: (v[sense] if stranded else v[0] + v[1]) for p, v in d.items()}
    prime = {p: (v[3] if sense == 1 else v[2]) for p, v in d.items()} if stranded else None
    m_cds = sum(cov[p] for p in range(s0, e1 + 1)) / (e1 - s0 + 1)
    print(f"{strain}: {len(paths)} run(s), atpE mean coverage {m_cds:.0f} "
          f"({'stranded' if stranded else 'unstranded'}); bins of 5 nt, coverage as a share of atpE")
    marks = {b_end: "atpB stop", h0: "y01 helix 2", h1: "helix 2 end", sd: "SD", s0: "atpE ATG"}
    lo_bin = None
    for p in range(b_end - 30, s0 + 40, 5):
        c = sum(cov[q] for q in range(p, p + 5)) / 5
        pr = sum(prime[q] for q in range(p, p + 5)) if prime else 0
        tag = " ".join("<" + v for k, v in marks.items() if k and p <= k < p + 5)
        print(f"   {p - b_end:+5d} {c / m_cds:5.2f} {pr:5d}  {tag}")
        if b_end < p and p + 4 < s0 and (lo_bin is None or c < lo_bin[1]):
            lo_bin = (p, c)
    if lo_bin:
        print(f"   lowest bin between the genes: {lo_bin[0] - b_end:+d} nt after atpB's last base, "
              f"{lo_bin[1] / m_cds:.2f} of atpE")


if __name__ == "__main__":
    main()
