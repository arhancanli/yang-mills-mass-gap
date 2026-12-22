#!/bin/zsh
# check_all.sh : compile every file in order into a new temporary folder and check the axioms.
# Files in one stage do not import each other and run side by side; JOBS=1 runs them one by one.
# Prints one line per file, the axioms of the final theorems and a RESULT line (exit 0 = all good);
# the same text is kept in check_all.log.  The temporary folder is removed at the end.
# Needs LEAN_PROJECT (Lean 4.33.1, compiled Mathlib v4.33.1), which is only read.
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
cd LEAN_PROJECT || finish "RESULT FAIL: Lean project not found" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
bad=$(grep -nwE 'sorry|admit|native_decide|axiom|unsafe|implemented_by|skipKernelTC' ${=STAGES} | grep -v '#print')
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
for st in $STAGES; do
  n=0
  for f in ${=st}; do comp $f & n=$((n+1)); [ $((n % JOBS)) -eq 0 ] && wait; done; wait
  for f in ${=st}; do
    m=${f:t:r}; say "$(cat $OUT/$m.res)"
    grep -q ' exit=0 ' $OUT/$m.res && [ -s $OUT/$m.olean ] ||
      { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
  done
done
grep 'depends on axioms' $OUT/YMFinal.log | tee -a $LOG
want=$(grep -c '^#print axioms' $F/YMFinal.lean)
have=$(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' $OUT/YMFinal.log)
[ $want -gt 0 ] && [ $want -eq $have ] || finish "RESULT FAIL: axioms ($have of $want lines as expected)" 1
finish "RESULT OK: all files compile; the $want theorems use propext, Classical.choice, Quot.sound only" 0
