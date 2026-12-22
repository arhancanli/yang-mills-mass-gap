#!/bin/zsh
# build.sh [names] : check the parts in order (default: all). Each part writes its .olean to $OUT so the next can import it.
D=${0:A:h}; OUT=${OUT:-/tmp/qv-transfer-build}; mkdir -p $OUT
[ $# -eq 0 ] && set -- YMBox Trace Fock Lattice Wilson
cd LEAN_PROJECT
for m in $@; do s=$SECONDS; R=$D; [ $m = YMBox ] && R=${D:h}
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=$R -o $OUT/$m.olean $R/$m.lean" > $OUT/$m.log 2>&1; r=$?
  echo "$m exit=$r time=$((SECONDS-s))s errors=$(grep -c 'error' $OUT/$m.log)"; grep -A3 'depends on' $OUT/$m.log; [ $r -eq 0 ] || break
done
