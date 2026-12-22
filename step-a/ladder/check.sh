#!/bin/zsh
# check.sh : compile every file this folder needs, in order, into a new temporary folder, check the
# axioms of all theorems listed with #print axioms, and check that Planted.lean is rejected.
# Prints one line per file and a RESULT line (exit 0 = all good); the text is kept in check.log.
# REUSE=folder takes the .olean files of the older parts from there if the source checksums agree
# (name.res files as written by this script or by ../final/check_all.sh).
# Needs a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built; it is only read.
# Give its folder in the variable LEAN_PROJECT.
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
[ -d "$LEAN_PROJECT" ] && cd "$LEAN_PROJECT" ||
  finish "RESULT FAIL: set LEAN_PROJECT to a Lake project with Lean 4.33.1 and Mathlib v4.33.1 built" 1
say "$(date '+%Y-%m-%d %H:%M %z')  $(~/.elan/bin/lake env lean --version)"
bad=$(grep -nwE 'sorry|sorryAx|admit|native_decide|axiom|axiomDecl|addDecl|unsafe|implemented_by|skipKernelTC|run_cmd|run_elab|run_meta|#eval|macro|elab' ${=OLD} ${=NEW})
[ -z "$bad" ] || finish "RESULT FAIL: forbidden word: $bad" 1
for st in $OLD $NEW; do
  n=0
  for f in ${=st}; do comp $f & n=$((n+1)); [ $((n % JOBS)) -eq 0 ] && wait; done; wait
  for f in ${=st}; do
    m=${f:t:r}; say "$(cat $OUT/$m.res)"
    grep -q ' exit=0 ' $OUT/$m.res && [ -s $OUT/$m.olean ] ||
      { head -c 3000 $OUT/$m.log | tee -a $LOG; finish "RESULT FAIL: $m" 1 }
    grep -q 'declaration uses' $OUT/$m.log && finish "RESULT FAIL: $m has an unfinished proof" 1
  done
done
NAMES=(Ladder:Ladder.rangeTransport_of_transport Ladder:Ladder.passes_boxSize
  Ladder:Ladder.boxSize_le Ladder:Ladder.passes_on_orbit
  Ladder:Ladder.passes_of_transport Ladder:Ladder.orbitTransport_iff
  Ladder:Ladder.passes_of_orbitTransport Ladder:Ladder.passes_of_chains
  Ladder:Ladder.chain_iff
  LadderBox:Ladder.pass_double LadderBox:Ladder.run_transport
  LadderBox:Ladder.run_rangeTransport LadderBox:Ladder.run_not_transport
  LadderBox:Ladder.run_not_rangeTransport LadderBox:Ladder.point_base_insufficient
  YMLadder:LatticeGauge.boxNumber_eq_wilsonZ YMLadder:LatticeGauge.boxNumber_small
  YMLadder:LatticeGauge.boxNumber_double YMLadder:LatticeGauge.transport_zero
  YMLadder:LatticeGauge.gap_of_transport YMLadder:LatticeGauge.tail_of_transport
  YMLadder:LatticeGauge.gap_on_orbits YMLadder:LatticeGauge.gap_of_orbit_transport
  YMLadder:LatticeGauge.orbit_transport_iff_ranges YMLadder:LatticeGauge.window_too_short
  YMLadder:LatticeGauge.gap_of_chains YMLadder:LatticeGauge.chain_iff_box
  YMLadder:LatticeGauge.SU2Transport_iff YMLadder:LatticeGauge.SU2_gap_of_transport)
for t in $NAMES; do
  grep "^'QV.${t#*:}' depends on axioms: \[propext, Classical.choice, Quot.sound\]\$" $OUT/${t%%:*}.log | tee -a $LOG | grep -q . ||
    finish "RESULT FAIL: axioms of ${t#*:}" 1
done
# the planted file must be rejected, with errors inside both planted theorems and none before them
comp $F/Planted.lean
p1=$(grep -n '^theorem planted_rate' $F/Planted.lean | cut -d: -f1)
p2=$(grep -n '^theorem planted_size' $F/Planted.lean | cut -d: -f1)
e0=0; e1=0; e2=0
for l in $(grep -oE 'Planted.lean:[0-9]+:[0-9]+: error' $OUT/Planted.log | cut -d: -f2); do
  if [ $l -lt $p1 ]; then e0=$((e0+1)); elif [ $l -lt $p2 ]; then e1=$((e1+1)); else e2=$((e2+1)); fi
done
grep -qiE 'unknown|unexpected token|expected token' $OUT/Planted.log && finish "RESULT FAIL: Planted.lean is rejected for a wrong reason" 1
say "Planted: errors before=$e0 in planted_rate=$e1 in planted_size=$e2"
[ $e0 -eq 0 ] && [ $e1 -gt 0 ] && [ $e2 -gt 0 ] || finish "RESULT FAIL: planted variants" 1
finish "RESULT OK: all files compile; ${#NAMES} theorems use propext, Classical.choice, Quot.sound only; both planted variants rejected" 0
