#!/bin/zsh
# check_all.sh : compile every file in order into a new temporary folder and check the axioms.
# Prints one line per file, the axioms of the final theorems, and a RESULT line (exit 0 = all good).
# Needs LEAN_PROJECT (Lean 4.33.1 with compiled Mathlib v4.33.1); it is only read.
F=${0:A:h}; A=${F:h}; OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-ym-final.XXXXXX") || exit 1
LAST=$F/check_all.log; : > $LAST; trap 'rm -rf $OUT' EXIT
say() { print -r -- "$*" | tee -a $LAST }
fail() { say "RESULT FAIL: $*"; exit 1 }
FILES=($A/YMBox.lean $A/transfer/{Trace,Fock,Lattice,Wilson}.lean $A/threshold/YMThreshold.lean
  $A/weak-test/YMWeakBox.lean $F/Reorder.lean $F/Shapes.lean $F/SUN.lean $F/YMFinal.lean)
cd LEAN_PROJECT || fail "Lean project not found"
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
if grep -nwE 'sorry|admit|native_decide|axiom|unsafe|implemented_by|skipKernelTC' $FILES | grep -v '#print' | tee -a $LAST | grep .
then fail "forbidden word in a source file"; fi
for f in $FILES; do
  m=${f:t:r}; s=$SECONDS
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
  r=$?; say "$m exit=$r time=$((SECONDS-s))s errors=$(grep -c 'error' $OUT/$m.log) sha256=$(shasum -a 256 $f | cut -c1-16)"
  [ $r -eq 0 ] || { head -c 3000 $OUT/$m.log | tee -a $LAST; fail $m }
done
tr '\n' ' ' < $OUT/YMFinal.log | sed "s/'QV\./\\
'QV./g" | grep 'depends on axioms' | sed 's/  */ /g' | tee -a $LAST
n=$(tr '\n' ' ' < $OUT/YMFinal.log | grep -o 'depends on axioms: \[[^]]*\]' | sort -u)
[ $(grep -c '^#print axioms' $F/YMFinal.lean) -eq $(tr '\n' ' ' < $OUT/YMFinal.log | grep -o 'depends on axioms' | wc -l) ] || fail "missing axiom line"
[ "$n" = "depends on axioms: [propext, Classical.choice, Quot.sound]" ] || fail "unexpected axioms: $n"
say "RESULT OK: all files compile; axioms propext, Classical.choice, Quot.sound only"
