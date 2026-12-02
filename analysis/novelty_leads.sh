#!/bin/sh
# novelty_leads.sh: search every published motif profile and Rfam filter HMM
# (work/novelty/refs_rfam.hmm, 11,051 profiles) against the three leads'
# homolog sets (last expansion round, r2.fa) and their full leader sets, the
# way novelty.py checks candidates (nhmmer -Z 0.1), at a permissive E <= 0.01
# so near misses show. Writes litcheck/novelty_leads/{targets.fa,hits.tbl}.
set -eu
cd "${RNA_FOLDS_DATA:-${RNA_FOLDS_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}/data}"
o=work/litcheck/novelty_leads
mkdir -p "$o"
[ -s "$o/hits.tbl" ] && { echo "novelty-leads: done before"; exit 0; }
y=yield
/usr/bin/python3 -I - "$o/targets.fa" \
  "y01h=$y/y01-Edaphobacter_paludis/exp_acido/q01321_2623386_2623550/r2.fa" \
  "y07h=$y/y07-Caldilinea_aerophila_DSM_14535_NBRC_1042/exp_chloro/q01011_2192104_2192236_f/r2.fa" \
  "y14h=$y/y14-Coraliomargarita_akajimensis_DSM_45221/exp_verruco/q01540_3273249_3273356/r2.fa" \
  "y01L=work/leaders/atpE_terri_all.fa" \
  "y07L=work/leaders/rpsF_caldilineales_all.fa" \
  "y14L=work/leaders/rplL_verruco.fa" <<'PY'
import sys
out = open(sys.argv[1] + ".part", "w")
for arg in sys.argv[2:]:
    tag, path = arg.split("=", 1)
    name, n = None, 0
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            n += 1
            out.write(">%s|%d|%s\n" % (tag, n, ln[1:].split()[0]))
        elif ln:
            out.write(ln.upper().replace("U", "T") + "\n")
    print(tag, n, "sequences", file=sys.stderr)
out.close()
import os
os.replace(sys.argv[1] + ".part", sys.argv[1])
PY
"${RNA_FOLDS_BIN:+$RNA_FOLDS_BIN/}nhmmer" --cpu 3 --noali -E 0.01 -Z 0.1 --tblout "$o/hits.tbl.part" -o /dev/null \
  work/novelty/refs_rfam.hmm "$o/targets.fa"
mv "$o/hits.tbl.part" "$o/hits.tbl"
echo "novelty-leads: $(grep -vc '^#' "$o/hits.tbl") hits at E <= 0.01"
