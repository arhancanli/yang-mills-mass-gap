#!/bin/zsh
# check_all.sh : compile every file in order into a new temporary folder and check the axioms.
# Files in one stage do not import each other and run side by side; JOBS=1 runs them one by one.
# Prints one line per file, the axioms of the final theorems and a RESULT line (exit 0 = all good);
# the same text is kept in check_all.log.  The temporary folder is removed at the end.
# Needs a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built; it is only read.
# Give its folder in the variable LEAN_PROJECT.
F=${0:A:h}; A=${F:h}; LOG=$F/check_all.log; JOBS=${JOBS:-5}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-ym-final.XXXXXX") || exit 1
: > $LOG
say() { print -r -- "$*" | tee -a $LOG }
finish() { rm -rf $OUT; say "$1"; exit $2 }
STAGES=("$A/YMBox.lean $A/transfer/Trace.lean $A/transfer/Fock.lean $A/threshold/YMThreshold.lean $F/SUN.lean"
  "$A/transfer/Lattice.lean $A/weak-test/YMWeakBox.lean $F/Reorder.lean $F/Shapes.lean"
  "$A/transfer/Wilson.lean" "$F/YMFinal.lean")
comp() {  # comp file : writes name.olean, name.log, name.res
  local f=$1 m=${1:t:r} s=$SECONDS r
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
  r=$?
  print -r -- "$m exit=$r time=$((SECONDS-s))s sha256=$(shasum -a 256 $f | cut -c1-16)" > $OUT/$m.res
}
[ -d "$LEAN_PROJECT" ] && cd "$LEAN_PROJECT" ||
  finish "RESULT FAIL: set LEAN_PROJECT to a Lake project with Lean 4.33.1 and Mathlib v4.33.1 built" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
bad=$(grep -nwE 'sorry|sorryAx|admit|native_decide|axiom|axiomDecl|addDecl|unsafe|implemented_by|skipKernelTC|run_cmd|run_elab|run_meta|#eval|macro|elab' ${=STAGES})
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
for st in $STAGES; do
  n=0
  for f in ${=st}; do comp $f & n=$((n+1)); [ $((n % JOBS)) -eq 0 ] && wait; done; wait
  for f in ${=st}; do
    m=${f:t:r}; say "$(cat $OUT/$m.res)"
    grep -q ' exit=0 ' $OUT/$m.res && [ -s $OUT/$m.olean ] ||
      { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
    grep -q 'declaration uses' $OUT/$m.log && finish "RESULT FAIL: $m has an unfinished proof" 1
  done
done
grep 'depends on axioms' $OUT/YMFinal.log | tee -a $LOG
NAMES=(weights_exist weights_unique gap_of_one_box tail_of_one_box gap_all_shapes tail_all_shapes
  gap_of_two_cubes gap_of_weak_test small_beta_gap gap_SU gap_SU2)
for t in $NAMES; do
  grep -q "^'QV.LatticeGauge.$t' depends on axioms: \[propext, Classical.choice, Quot.sound\]\$" $OUT/YMFinal.log ||
    finish "RESULT FAIL: axioms of $t" 1
done
finish "RESULT OK: all files compile; the ${#NAMES} theorems use propext, Classical.choice, Quot.sound only" 0
