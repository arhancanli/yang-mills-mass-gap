#!/bin/sh
# Runs the second version (Revision 1). PYTHON must have python-flint, mpmath, numpy. About 3 minutes of processor time; with the argument mc also the
# Monte Carlo tests (evidence, about 4 minutes of processor time). Compiled programs live in a temporary folder and are removed.
# Stops with an error if a cell is not below its threshold or if a planted wrong input is accepted.
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; export PYTHONDONTWRITEBYTECODE=1; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
"$PYTHON" -I -B cert2.py cover 0.85 0.0445 > cover2.log; tail -1 cover2.log
"$PYTHON" -I -B cert2.py cover 0.8 0.0217 > cover2_080.log; tail -1 cover2_080.log
"$PYTHON" -I -B cert2.py 0.5 0.6 0.65 0.7 0.75 0.77 0.8 0.82 0.84 0.85 0.856 > cert2.log
"$PYTHON" -I -B cert2.py planted >> cert2.log; grep -c -- '-> rejected' cert2.log; tail -1 cert2.log
"$PYTHON" -I -B check2.py > check2.log; grep 'RESULT cover' check2.log; grep -c -- '-> rejected' check2.log; tail -1 check2.log
"$PYTHON" -I -B gap2.py > gap2.log; "$PYTHON" -I -B cert2.py gap 0.0218 >> gap2.log; "$PYTHON" -I -B z2test.py > z2test.log; tail -1 z2test.log; "$PYTHON" -I -B counts.py > counts.log
if [ "$1" = mc ]; then
  cc -O3 -o "$T/mc2" mc2.c -lm; for i in 1 2 3; do "$T/mc2" 0.85 40000000 $((i*7919)) > "$T/m$i"; done; "$PYTHON" -I -B mc2_compare.py "$T/m1" "$T/m2" "$T/m3" > mc2.log; tail -1 mc2.log
  cc -O3 -o "$T/merge" merge.c -lm; for b in 0.85 1.0 1.1; do "$T/merge" $b 60000000 5; done > merge.log
fi
