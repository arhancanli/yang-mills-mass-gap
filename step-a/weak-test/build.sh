#!/bin/zsh
# build.sh WB1 WB2 ... : check the parts in order; each part writes its .olean to $OUT so the next can import it
D=${0:A:h}; OUT=${OUT:-${TMPDIR:-/tmp}/qv-wb}; mkdir -p $OUT
cd LEAN_PROJECT
for m in $@; do s=$SECONDS
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=$D -o $OUT/$m.olean $D/$m.lean" > $OUT/$m.log 2>&1; r=$?
  echo "$m exit=$r time=$((SECONDS-s))s errors=$(grep -c 'error' $OUT/$m.log)"; [ $r -eq 0 ] || break
done
sed 's|/Users.*/weak-test/||' $OUT/$m.log | cut -c1-400 | head -${N:-60}
