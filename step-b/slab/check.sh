#!/bin/zsh
# check.sh : compile the files of this folder one by one and check the result.  Output also in check.log.
#   words    no sorry, axiom, native_decide or similar in the sources
#   build    every file compiles, one Lean process at a time
#   axioms   every #print axioms line shows propext, Classical.choice, Quot.sound only
#   planted  Lean rejects both false variants in Planted.lean, and accepts the control before them
# Settings (environment variables):
#   LEAN_PROJECT  a Lake project with Lean 4.33.1 and compiled Mathlib v4.33.1; it is only read
#   REUSE         folders (separated by ":") with compiled files of ../../step-a and ..; a compiled
#                 file is reused if it is newer than its source and nothing it needs was compiled
#                 again.  If REUSE is not set, everything is compiled from the sources.
# The compiled files go to a temporary folder, which is removed at the end.
F=${0:A:h}; A=$F/../../step-a; B=$F/..; LOG=$F/check.log
P=${LEAN_PROJECT:-LEAN_PROJECT}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-slab.XXXXXX") || exit 1
: > $LOG
say() { print -r -- "$*" | tee -a $LOG }
finish() { rm -rf $OUT; say "$1"; exit $2 }
MINE=(SlabOp SlabSpec SlabGeom SlabFeature SlabKer SlabWilson SlabGap)
DEPS=($A/YMBox.lean $A/transfer/Trace.lean $A/transfer/Fock.lean $A/threshold/YMThreshold.lean
  $A/final/SUN.lean $A/transfer/Lattice.lean $A/weak-test/YMWeakBox.lean $A/final/Reorder.lean
  $A/final/Shapes.lean $A/transfer/Wilson.lean $A/final/YMFinal.lean
  $B/Torus.lean $B/Limit.lean $B/Hilbert.lean $B/Box.lean $B/Join.lean)
wait_mem() { command -v memory_pressure > /dev/null || return
  while [ $(memory_pressure | tail -1 | grep -oE '[0-9]+') -lt 20 ]; do sleep 20; done }
comp() {  # comp file : writes name.olean and name.log, returns the exit code of Lean
  local f=$1 m=${1:t:r}
  wait_mem
  LEAN_NUM_THREADS=2 nice -n 15 lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
}
path=($HOME/.elan/bin $path)
cd $P || finish "RESULT FAIL: Lean project not found" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(lake env lean --version)"
bad=$(cd $F; grep -nwE 'sorry|admit|native_decide|axiom|unsafe|implemented_by|skipKernelTC|extern' ${^MINE}.lean | grep -v '#print')
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
say "words    OK"
fresh=()   # names compiled in this run
for f in $DEPS; do
  m=${f:t:r}; old=
  for d in ${(s.:.)REUSE}; do [ $d/$m.olean -nt $f ] && old=$d/$m.olean && break; done
  for i in $(grep -E '^import ' $f | awk '{print $2}'); do (( ${fresh[(Ie)$i]} )) && old=; done
  h=$(shasum -a 256 $f | cut -c1-16)
  if [ -n "$old" ]; then
    cp $old $OUT/$m.olean; say "reused   $m sha256=$h"
  else
    s=$SECONDS; comp $f; r=$?
    say "build    $m exit=$r time=$((SECONDS-s))s sha256=$h"
    [ $r -eq 0 ] || finish "RESULT FAIL: $m" 1
    fresh+=$m
  fi
done
want=0; have=0
for m in $MINE; do
  s=$SECONDS; comp $F/$m.lean; r=$?
  say "build    $m.lean exit=$r time=$((SECONDS-s))s sha256=$(shasum -a 256 $F/$m.lean | cut -c1-16)"
  [ $r -eq 0 ] && [ -s $OUT/$m.olean ] || { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
  want=$((want + $(grep -c '^#print axioms' $F/$m.lean)))
  have=$((have + $(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' $OUT/$m.log)))
  grep -h 'depends on axioms' $OUT/$m.log | tee -a $LOG
done
[ $want -gt 0 ] && [ $want -eq $have ] || finish "RESULT FAIL: axioms ($have of $want lines as expected)" 1
say "axioms   OK ($want theorems)"
comp $F/Planted.lean && finish "RESULT FAIL: the planted variants compile" 1
p1=$(grep -n '^theorem planted_order' $F/Planted.lean | cut -d: -f1)
p2=$(grep -n '^theorem planted_time' $F/Planted.lean | cut -d: -f1)
e0=0; e1=0; e2=0
for l in $(grep -oE 'Planted\.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | cut -d: -f2); do
  if [ $l -lt $p1 ]; then e0=$((e0+1)); elif [ $l -lt $p2 ]; then e1=$((e1+1)); else e2=$((e2+1)); fi
done
odd=$(grep -E 'Planted\.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | grep -viE 'type mismatch' | head -1)
[ -z "$odd" ] || finish "RESULT FAIL: planted variants, wrong kind of error: $odd" 1
[ $e0 -eq 0 ] && [ $e1 -gt 0 ] && [ $e2 -gt 0 ] ||
  finish "RESULT FAIL: planted variants (errors before: $e0, planted_order: $e1, planted_time: $e2)" 1
say "planted  OK: both false variants rejected with a type mismatch, control accepted"
finish "RESULT OK" 0
