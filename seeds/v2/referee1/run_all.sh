#!/bin/sh
# Referee tests for SEEDS2.md. PYTHON must have python-flint, mpmath, numpy. Without argument: series, exact Z_2, comparisons with the stored samples (about 2 minutes
# of processor time). With the argument mc the samples are drawn again first (about 3 minutes of processor time). Compiled programs live in a temporary folder.
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}
if [ "$1" = mc ]; then
  T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; for p in box ov2 layer; do cc -O3 -o "$T/$p" $p.c -lm; done; r() { echo "$* | $("$T/box" "$@")"; }
  for m in 0 1 3 7; do "$T/ov2" 0.85 $m 2400000 11; done > ov2_0.85.log; for m in 0 1 3 7; do "$T/ov2" 0.80 $m 800000 12; done > ov2_0.80.log; for m in 0 1; do "$T/ov2" 1.70 $m 800000 13; done > ov2_1.70.log
  "$T/layer" 0.85 30000000 5 > layer_0.85.log
  { for t in 0 1 3 7; do r 3 2 2 2 0 $t 0.85 5e7 3; done; for t in 0 1; do r 3 2 2 2 0 $t 1.70 5e7 3; done; for t in 0 4 20 52; do r 4 4 2 2 2 0 $t 0.85 1.5e8 4; done; for t in 0 32; do r 4 4 4 2 2 0 $t 0.85 2.5e8 5; done
    r 3 4 4 4 0 0 0.85 1e8 6; r 3 4 4 2 4 0 0.85 1e8 6; r 3 4 2 2 6 0 0.85 6e7 6; r 4 2 2 2 2 15 0 0.85 1e8 6; } > box_0.85.log
  { r 4 2 4 4 4 0 0 0.85 2.2e8 7; r 4 4 4 4 4 0 0 0.85 2.6e8 7; } > box_big_0.85.log
  { for t in 0 4 20 52; do r 4 4 2 2 2 0 $t 0.80 5e7 14; done; for t in 0 7; do r 3 2 2 2 0 $t 0.80 2e7 13; done; r 4 2 4 4 4 0 0 0.80 1e8 17; } > box_0.80.log
fi
for p in series_gap cells080 z2ref2 compare2 planted; do "$PYTHON" -I -B $p.py > $p.log; tail -1 $p.log; done
