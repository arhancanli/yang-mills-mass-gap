#!/bin/zsh
# sequential: one program at a time
cd "$(dirname "$0")"
for e in 1.0 1.4 1.8; do
  nice ./aniso_mc 48 48 2 2 0 $e 0 1 300 1600 2 16 21 > runs/corner_e$e.txt
  for B in 10 40 160; do
    nice ./aniso_mc 48 48 2 2 $B $e 0 0 300 1600 2 16 31 > runs/full_B${B}_e$e.txt
  done
done
echo ALLDONE > runs/done.txt
