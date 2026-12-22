#!/bin/sh
# Monte Carlo for section 2 of SIGN.md. BIN = directory (outside this folder) that holds the compiled wk.
for b in 10 20 40 100 400; do $BIN/wk 2 $b 4000000 1$b; done
for b in 10 20 40 100; do $BIN/wk 4 $b 250000 2$b; done
for b in 10 20; do $BIN/wk 3 $b 800000 3$b; done
$BIN/wk 6 10 60000 41; $BIN/wk 6 20 60000 42
$BIN/wk 2 10 400000 5 planted
echo RESULT wk done
