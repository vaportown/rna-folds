#!/bin/sh
# Curate y07's held-out sequence-only alignment on the RNA strand.
# curate.sh "<+ strand pairs>" <out name>   (run in data/work/y07_three)
set -eu
A=${RNA_FOLDS_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}/analysis
P=$1; name=$2
mkdir -p curate
/usr/bin/python3 -I $A/y14_checks/curate.py seqonly.test.sto curate/$name.plus.sto $P
/usr/bin/python3 -I $A/y07_checks/revcomp_sto.py curate/$name.plus.sto curate/$name.sto
R=""
for p in $P; do i=${p%-*}; j=${p#*-}; R="$R $((129-j))-$((129-i))"; done
echo "RNA-strand pairs:$R"
/usr/bin/python3 -I $A/y14_checks/pairable.py curate/$name.sto $R
