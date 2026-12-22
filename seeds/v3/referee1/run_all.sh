#!/bin/sh
# Repeats the referee's tests.  PYTHON must have python-flint, mpmath, numpy, scipy.  One program at a time, under 1 GB, about 5 minutes; compiled programs go to a temporary folder.
set -e; cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; CC=${CC:-cc}; P="$PYTHON -I -B"; export LAYER_GB=0.7
$CC -O3 -o "$T/layer" ../layer.c -lm; $CC -O3 -DZ2 -o "$T/layerz" ../layer.c -lm 2>/dev/null; for f in mcref3 boxref3; do $CC -O3 -ffast-math -o "$T/$f" $f.c -lm; done
$P z2ref3.py > z2ref3.log; $P z2stated.py .. "$T/layerz" "$T" > z2stated.log
"$T/mcref3" 0.9 12000000 7 > mcref3_0.90.log; for m in "" --px7 plant; do $P ovref3.py .. "$T/layer" "$T" mcref3_0.90.log $m; done > ovref3.log
$P tailref3.py .. "$T/layer" "$T" 0.9 > tailref3.log; $P facelabel.py .. "$T/layer" "$T" 1.82 11 > facelabel.log; $P limit.py .. 0.9 0.91 0.92 0.95 1.0 > limit.log
{ "$T/boxref3" 0 0.91 10 600000 3 4 4 2; "$T/boxref3" 0.85 0.91 2 150000 11 2 4 4 4; "$T/boxref3" 0.85 0.91 2 80000 12 4 4 4 4; } > boxref3.log
