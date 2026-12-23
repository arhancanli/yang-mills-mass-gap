#!/bin/zsh
date
for b in 2.3 3 4 6 10; do for r in 8; do k=$((b*r)); for N in 8 12 16; do nice -n 15 ./bg $N $b $k 1 300 300 1 3; done; nice -n 15 ./bg 12 $b $k 1 300 300 0 4;  nice -n 15 ./bg 12 $b $k 0 300 300 0 4; done; done
date
