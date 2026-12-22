#!/bin/zsh
# check.sh : compile every file this folder needs, in order, into a new temporary folder, check the
# axioms of all theorems listed with #print axioms, and check that Planted.lean is rejected.
# Prints one line per file and a RESULT line (exit 0 = all good); the text is kept in check.log.
# REUSE=folder takes the .olean files of the older parts from there if the source checksums agree
# (name.res files as written by this script or by ../final/check_all.sh).
# Needs LEAN_PROJECT (Lean 4.33.1, compiled Mathlib v4.33.1), only read.
F=${0:A:h}; A=${F:h}; LOG=$F/check.log; JOBS=${JOBS:-3}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-ym-ladder.XXXXXX") || exit 1
: > $LOG
say() { print -r -- "$*" | tee -a $LOG }
finish() { rm -rf $OUT; say "$1"; exit $2 }
OLD=("$A/YMBox.lean $A/transfer/Trace.lean $A/transfer/Fock.lean $A/threshold/YMThreshold.lean $A/final/SUN.lean"
  "$A/transfer/Lattice.lean $A/weak-test/YMWeakBox.lean $A/final/Reorder.lean $A/final/Shapes.lean"
  "$A/transfer/Wilson.lean" "$A/final/YMFinal.lean")
NEW=("$F/Ladder.lean" "$F/LadderBox.lean" "$F/YMLadder.lean")
sha() { shasum -a 256 $1 | cut -c1-16 }
comp() {  # comp file : writes name.olean, name.log, name.res
  local f=$1 m=${1:t:r} s=$SECONDS r
  if [ -n "$REUSE" ] && [ ${f:h} != $F ] && [ -s $REUSE/$m.olean ] &&
     grep -q " exit=0 .*sha256=$(sha $f)" $REUSE/$m.res; then
    cp $REUSE/$m.olean $OUT/; print -r -- "$m exit=0 reused sha256=$(sha $f)" > $OUT/$m.res; return
  fi
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
  r=$?
  print -r -- "$m exit=$r time=$((SECONDS-s))s sha256=$(sha $f)" > $OUT/$m.res
}
cd LEAN_PROJECT || finish "RESULT FAIL: Lean project not found" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
bad=$(grep -nwE 'sorry|admit|native_decide|axiom|unsafe|implemented_by|skipKernelTC' ${=OLD} ${=NEW} | grep -v '#print')
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
for st in $OLD $NEW; do
  n=0
  for f in ${=st}; do comp $f & n=$((n+1)); [ $((n % JOBS)) -eq 0 ] && wait; done; wait
  for f in ${=st}; do
    m=${f:t:r}; say "$(cat $OUT/$m.res)"
    grep -q ' exit=0 ' $OUT/$m.res && [ -s $OUT/$m.olean ] ||
      { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
  done
done
want=0; have=0
for f in $NEW; do
  m=${f:t:r}; grep 'depends on axioms' $OUT/$m.log | tee -a $LOG
  want=$((want + $(grep -c '^#print axioms' $f)))
  have=$((have + $(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' $OUT/$m.log)))
done
[ $want -gt 0 ] && [ $want -eq $have ] || finish "RESULT FAIL: axioms ($have of $want lines as expected)" 1
# the planted file must be rejected, with errors inside both planted theorems and none before them
comp $F/Planted.lean
p1=$(grep -n '^theorem planted_rate' $F/Planted.lean | cut -d: -f1)
p2=$(grep -n '^theorem planted_size' $F/Planted.lean | cut -d: -f1)
e0=0; e1=0; e2=0
for l in $(grep -oE 'Planted.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | cut -d: -f2); do
  if [ $l -lt $p1 ]; then e0=$((e0+1)); elif [ $l -lt $p2 ]; then e1=$((e1+1)); else e2=$((e2+1)); fi
done
say "Planted: errors before=$e0 in planted_rate=$e1 in planted_size=$e2"
[ $e0 -eq 0 ] && [ $e1 -gt 0 ] && [ $e2 -gt 0 ] || finish "RESULT FAIL: planted variants" 1
finish "RESULT OK: all files compile; $want theorems use propext, Classical.choice, Quot.sound only; both planted variants rejected" 0
