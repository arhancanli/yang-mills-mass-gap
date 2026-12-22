#!/bin/bash
# All Monte Carlo runs of ROUTES2.md, one process at a time.  BIN = directory for the compiled programs (outside this folder).
BIN=${BIN:?set BIN}; cc -O3 -o $BIN/r4b r4.c -lm; cc -O3 -o $BIN/on2d on2d.c -lm
if [ "$1" = elec ]; then
for a in "2 4 0.77 8" "2 4 1.0 10" "2 4 1.3 15" "2 4 1.6 15" "2 4 1.9 15" "2 4 2.3 15" "3 6 1.0 15" "3 6 1.3 20" "3 6 1.6 20" "3 6 1.9 25" "3 6 2.3 25" "4 8 1.9 30" "4 8 2.1 30"; do $BIN/r4b e $a 11; done > elec.log; fi
echo START $(date) > sign.log
for b in 0.77 1.0 1.2 1.3 1.4; do $BIN/r4b t 2 4 $b 20 21; done > tail.log
for b in 1.0 1.3 1.5 1.7 1.9; do $BIN/r4b t 3 6 $b 28 22; done >> tail.log
echo "planted: Ising in the ordered phase, the sign must fail" >> sign.log
$BIN/on2d 1 16 0.48 15 3 >> sign.log
for b in 1.0 1.5 2.0 2.5 3.5; do for r in "4 1.5" "8 3" "16 6" "32 15"; do set -- $r; $BIN/on2d 4 $1 $b $2 7 >> sign.log; done; done
for b in 1.0 1.4 1.6 1.8 2.5; do for r in "4 1.5" "8 3" "16 6" "32 15"; do set -- $r; $BIN/on2d 3 $1 $b $2 8 >> sign.log; done; done
for r in "3 2.0 20" "3 2.2 20" "3 2.4 20" "3 2.8 20" "3 3.5 20" "3 5.0 20" "6 2.3 60" "6 2.6 60"; do $BIN/r4b d $r 9 >> sign.log; done
echo RESULT done $(date) >> sign.log
