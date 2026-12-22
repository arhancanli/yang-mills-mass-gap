#!/bin/zsh
# check.sh : compile the files of this folder one by one and check the result.  Output also in check.log.
#   words    no sorry, axiom, native_decide or similar in the sources
#   build    every file compiles, one Lean process at a time
#   axioms   every #print axioms line shows propext, Classical.choice, Quot.sound only
#   planted  Lean rejects both false variants in Planted.lean, and accepts the control before them
# Settings (environment variables):
#   LEAN_PROJECT  a Lake project with Lean 4.33.1 and compiled Mathlib v4.33.1; it is only read
#   STEPA         a folder with the compiled files of ../step-a/final (YMFinal.olean and what it
#                 imports).  If it is not set, the 11 source files of step-a are compiled first.
# The compiled files go to a temporary folder, which is removed at the end.
F=${0:A:h}; A=$F/../step-a; LOG=$F/check.log
P=${LEAN_PROJECT:?set LEAN_PROJECT, see README.md}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-step-b.XXXXXX") || exit 1
: > $LOG
say() { print -r -- "$*" | tee -a $LOG }
finish() { rm -rf $OUT; say "$1"; exit $2 }
MINE=(Torus Limit Hilbert Model Box Join Trivial)
SA=(YMBox.lean transfer/Trace.lean transfer/Fock.lean threshold/YMThreshold.lean final/SUN.lean
  transfer/Lattice.lean weak-test/YMWeakBox.lean final/Reorder.lean final/Shapes.lean
  transfer/Wilson.lean final/YMFinal.lean)
wait_mem() { command -v memory_pressure > /dev/null || return
  while [ $(memory_pressure | tail -1 | grep -oE '[0-9]+') -lt 20 ]; do sleep 20; done }
comp() {  # comp file : writes name.olean and name.log, returns the exit code of Lean
  local f=$1 m=${1:t:r}
  wait_mem
  LEAN_NUM_THREADS=2 nice -n 15 lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT:$STEPA lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
}
path=($HOME/.elan/bin $path)
cd $P || finish "RESULT FAIL: Lean project not found" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(lake env lean --version)"
bad=$(cd $F; grep -nwE 'sorryAx|sorry|admit|native_decide|axiom|unsafe|implemented_by|skipKernelTC|extern' ${^MINE}.lean | grep -v '#print')
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
say "words    OK"
if [ -z "$STEPA" ]; then
  for f in $SA; do
    s=$SECONDS; comp $A/$f; r=$?
    say "build    step-a/$f exit=$r time=$((SECONDS-s))s sha256=$(shasum -a 256 $A/$f | cut -c1-16)"
    [ $r -eq 0 ] || finish "RESULT FAIL: step-a/$f" 1
  done
else
  # compiled before: the sources must be the ones of the log of step-a/final
  for f in $SA; do
    h=$(shasum -a 256 $A/$f | cut -c1-16)
    [ -s $STEPA/${f:t:r}.olean ] && grep -q "^${f:t:r} exit=0 .*sha256=$h" $A/final/check_all.log ||
      finish "RESULT FAIL: step-a/$f does not match its log" 1
  done
  say "build    step-a: compiled files reused; the 11 sources match step-a/final/check_all.log"
fi
want=0; have=0
for m in $MINE; do
  s=$SECONDS; comp $F/$m.lean; r=$?
  say "build    $m.lean exit=$r time=$((SECONDS-s))s sha256=$(shasum -a 256 $F/$m.lean | cut -c1-16)"
  [ $r -eq 0 ] && [ -s $OUT/$m.olean ] || { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
  want=$((want + $(grep -c '^#print axioms' $F/$m.lean)))
  have=$((have + $(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' $OUT/$m.log)))
done
grep -h 'depends on axioms' $OUT/*.log | sort | tee -a $LOG
[ $want -gt 0 ] && [ $want -eq $have ] || finish "RESULT FAIL: axioms ($have of $want lines as expected)" 1
say "axioms   OK ($want theorems)"
for t in Construction.mass_gap_of_test Construction.osState TimeOrdered.decay_of_torus_bounds \
  TimeOrdered.gap TimeOrdered.vacuum_unique TimeOrdered.spectrum_E TimeOrdered.energy_ge \
  Model.model_sharp Model.two_phases Trivial.hypotheses_consistent; do
  cat $OUT/*.log | grep -qxF "'QV.Continuum.$t' depends on axioms: [propext, Classical.choice, Quot.sound]" ||
    finish "RESULT FAIL: no axioms line for $t" 1
done
say "names    OK"
comp $F/Planted.lean && finish "RESULT FAIL: the planted variants compile" 1
p1=$(grep -n '^theorem planted_kappa' $F/Planted.lean | cut -d: -f1)
p2=$(grep -n '^theorem planted_rate' $F/Planted.lean | cut -d: -f1)
e0=0; e1=0; e2=0
for l in $(grep -oE 'Planted\.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | cut -d: -f2); do
  if [ $l -lt $p1 ]; then e0=$((e0+1)); elif [ $l -lt $p2 ]; then e1=$((e1+1)); else e2=$((e2+1)); fi
done
odd=$(grep -E 'Planted\.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | grep -viE 'type mismatch' | head -1)
[ -z "$odd" ] || finish "RESULT FAIL: planted variants, wrong kind of error: $odd" 1
[ $e0 -eq 0 ] && [ $e1 -gt 0 ] && [ $e2 -gt 0 ] ||
  finish "RESULT FAIL: planted variants (errors before: $e0, planted_kappa: $e1, planted_rate: $e2)" 1
say "planted  OK: both false variants rejected with a type mismatch, control accepted"
finish "RESULT OK" 0
