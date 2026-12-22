#!/bin/zsh
# check.sh : compile every file this folder needs, in order, into a new temporary folder, check the
# axioms of the final theorems and check that each planted variant is rejected.
# Prints one line per file and a RESULT line (exit 0 = all good); the text is kept in check.log.
# REUSE=folder takes the .olean files of the older parts from there if the source checksums agree
# (name.res files as written by this script, by ../ladder/check.sh or by ../final/check_all.sh).
# JOBS files are compiled side by side (default 1).  WAITMEM=20 waits for 20 per cent free memory (macOS).
# Needs a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built; it is only read.
# Give its folder in the variable LEAN_PROJECT.
# REUSEALL=1 takes the files of this folder from REUSE too; LOGNAME changes the name of the log.
F=${0:A:h}; A=${F:h}; LOG=$F/${LOGNAME:-check.log}; JOBS=${JOBS:-1}; WAITMEM=${WAITMEM:-0}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/qv-ym-058.XXXXXX") || exit 1
: > $LOG
say() { print -r -- "$*" | tee -a $LOG }
finish() { [ -n "$KEEP" ] && { mkdir -p $KEEP; cp $OUT/*.(olean|res|log) $KEEP/ }; rm -rf $OUT; say "$1"; exit $2 }
OLD=("$A/YMBox.lean $A/transfer/Trace.lean $A/transfer/Fock.lean $A/threshold/YMThreshold.lean $A/final/SUN.lean"
  "$A/transfer/Lattice.lean $A/weak-test/YMWeakBox.lean $A/final/Reorder.lean $A/final/Shapes.lean"
  "$A/transfer/Wilson.lean" "$A/final/YMFinal.lean"
  "$A/ladder/Ladder.lean" "$A/ladder/LadderBox.lean" "$A/ladder/YMLadder.lean")
NEW=("$F/Purity.lean" "$F/Growth.lean" "$F/Rows.lean" "$F/RowsData.lean" "$F/OneBox.lean" "$F/Wilson58.lean"
  "$F/Ladder58.lean")
sha() { shasum -a 256 $1 | cut -c1-16 }
comp() {  # comp file : writes name.olean, name.log, name.res
  local f=$1 m=${1:t:r} s=$SECONDS r
  if [ -n "$REUSE" ] && [ ${f:h} != $F -o -n "$REUSEALL" ] && [ -s $REUSE/$m.olean ] &&
     grep -q " exit=0 .*sha256=$(sha $f)" $REUSE/$m.res; then
    cp $REUSE/$m.olean $OUT/; [ -e $REUSE/$m.log ] && cp $REUSE/$m.log $OUT/; print -r -- "$m exit=0 reused sha256=$(sha $f)" > $OUT/$m.res; return
  fi
  if [ $WAITMEM -gt 0 ]; then
    while [ $(memory_pressure | tail -1 | grep -oE '[0-9]+') -lt $WAITMEM ]; do sleep 20; done
  fi
  LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c \
    "LEAN_PATH=\$LEAN_PATH:$OUT lean --root=${f:h} -o $OUT/$m.olean $f" > $OUT/$m.log 2>&1
  r=$?
  print -r -- "$m exit=$r time=$((SECONDS-s))s sha256=$(sha $f)" > $OUT/$m.res
}
[ -d "$LEAN_PROJECT" ] && cd "$LEAN_PROJECT" ||
  finish "RESULT FAIL: set LEAN_PROJECT to a Lake project with Lean 4.33.1 and Mathlib v4.33.1 built" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
bad=$(grep -nwE 'sorry|sorryAx|admit|native_decide|ofReduceBool|axiom|axiomDecl|addDecl|unsafe|implemented_by|skipKernelTC|run_cmd|run_elab|run_meta|#eval|macro|elab' ${=OLD} ${=NEW})
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
for st in $OLD $NEW; do
  n=0
  for f in ${=st}; do comp $f & n=$((n+1)); [ $((n % JOBS)) -eq 0 ] && wait; done; wait
  for f in ${=st}; do
    m=${f:t:r}; say "$(cat $OUT/$m.res)"
    grep -q ' exit=0 ' $OUT/$m.res && [ -s $OUT/$m.olean ] ||
      { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
    [ -e $OUT/$m.log ] && grep -q 'declaration uses' $OUT/$m.log && finish "RESULT FAIL: $m has an unfinished proof" 1
  done
done
want=0; have=0
for m in Wilson58 Ladder58; do
  want=$((want + $(grep -c '^#print axioms' $F/$m.lean)))
  grep 'depends on axioms' $OUT/$m.log | tee -a $LOG
  have=$((have + $(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' $OUT/$m.log)))
done
[ $want -gt 0 ] && [ $want -eq $have ] || finish "RESULT FAIL: axioms ($have of $want lines as expected)" 1
# the planted file must be rejected: errors inside each planted theorem, none before the first one
comp $F/Planted.lean
P=(planted_070 planted_one planted_table); at=(); cnt=(0 0 0 0)
for p in $P; do at+=($(grep -n "^theorem $p" $F/Planted.lean | cut -d: -f1)); done
for l in $(grep -oE 'Planted.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | cut -d: -f2); do
  k=1; for a in $at; do [ $l -ge $a ] && k=$((k+1)); done; cnt[$k]=$((cnt[$k]+1))
done
grep -E 'error|⊢|False|evaluat' $OUT/Planted.log | sed 's/^.*Planted.lean/Planted.lean/' | head -12 | tee -a $LOG
grep -qiE 'unknown|unexpected token|expected token|type mismatch' $OUT/Planted.log && finish "RESULT FAIL: Planted.lean is rejected for a wrong reason" 1
say "Planted: errors before=$cnt[1] planted_070=$cnt[2] planted_one=$cnt[3] planted_table=$cnt[4]"
[ $cnt[1] -eq 0 ] && [ $cnt[2] -gt 0 ] && [ $cnt[3] -gt 0 ] && [ $cnt[4] -gt 0 ] || finish "RESULT FAIL: planted variants" 1
finish "RESULT OK: all files compile; the $want theorems use propext, Classical.choice, Quot.sound only; the three planted variants are rejected" 0
