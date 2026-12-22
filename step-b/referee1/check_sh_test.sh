#!/bin/zsh
# Referee test of ../check.sh on tiny copies with planted defects.  No Mathlib, no rebuild of step-a or step-b.
# Each case: a temporary tree with the real check.sh and tiny Lean files with the same names.
B=${0:A:h}/..; TMP=$(mktemp -d "${TMPDIR:-/tmp}/ref-step-b.XXXXXX") || exit 1
trap 'rm -rf $TMP' EXIT
path=($HOME/.elan/bin $path)
mkdir -p $TMP/proj; print -r -- 'leanprover/lean4:v4.33.1' > $TMP/proj/lean-toolchain
print -r -- 'name = "tiny"' > $TMP/proj/lakefile.toml
SA=(YMBox.lean transfer/Trace.lean transfer/Fock.lean threshold/YMThreshold.lean final/SUN.lean
  transfer/Lattice.lean weak-test/YMWeakBox.lean final/Reorder.lean final/Shapes.lean transfer/Wilson.lean final/YMFinal.lean)
fresh() {  # a clean tiny tree; the compiled step-a files are stubs (never imported here)
  rm -rf $TMP/t; mkdir -p $TMP/t/step-b $TMP/t/ol $TMP/t/step-a/{final,transfer,threshold,weak-test}
  cp $B/check.sh $TMP/t/step-b/
  for f in $SA; do print -r -- "-- $f" > $TMP/t/step-a/$f; print stub > $TMP/t/ol/${f:t:r}.olean
    print -r -- "${f:t:r} exit=0 time=1s sha256=$(shasum -a 256 $TMP/t/step-a/$f | cut -c1-16)" >> $TMP/t/step-a/final/check_all.log; done
  for m in Torus Limit Hilbert Model Box Join Trivial; do
    print -r -- "theorem main_$m (p : Prop) : p ∨ ¬p := Classical.em p
#print axioms main_$m" > $TMP/t/step-b/$m.lean; done
  print -r -- 'namespace Tiny
theorem control : 1 = 1 := rfl
theorem planted_kappa : 1 = 2 := (rfl : 1 = 1)
theorem planted_rate : 1 = 3 := (rfl : 1 = 1)' > $TMP/t/step-b/Planted.lean
}
D=$TMP/t/step-b
run() {  # run name expected
  LEAN_PROJECT=$TMP/proj STEPA=$TMP/t/ol $D/check.sh > /dev/null 2>&1; local r=$?
  local got=$(tail -1 $D/check.log); local v=PASS; [[ $got == RESULT\ OK* ]] || v=REJECT
  print -r -- "$1 | wanted $2 | got $v (exit $r) | $got"
}
fresh; run "clean copy" PASS
fresh; print 'theorem x : False := sorry' >> $D/Torus.lean; run "sorry" REJECT
fresh; print 'theorem main_Torus (p : Prop) : p ∨ ¬p := sorryAx _ false
#print axioms main_Torus' > $D/Torus.lean; run "sorryAx in a printed theorem" REJECT
fresh; print 'axiom bad : False -- #print
theorem main_Torus (p : Prop) : p ∨ ¬p := bad.elim
#print axioms main_Torus' > $D/Torus.lean; run "new axiom, word filter evaded" REJECT
fresh; print 'theorem y : 1 = 2 := rfl' >> $D/Torus.lean; run "compile error" REJECT
fresh; print -- '-- changed' >> $TMP/t/step-a/YMBox.lean; run "step-a source changed" REJECT
fresh; print 'namespace Tiny
theorem control : 1 = 2 := (rfl : 1 = 1)
theorem planted_kappa : 1 = 2 := (rfl : 1 = 1)
theorem planted_rate : 1 = 3 := (rfl : 1 = 1)' > $D/Planted.lean; run "control broken" REJECT
fresh; print 'namespace Tiny
theorem control : 1 = 1 := rfl
theorem planted_kappa : 1 = 1 := rfl
theorem planted_rate : 1 = 3 := (rfl : 1 = 1)' > $D/Planted.lean; run "one planted variant is true" REJECT
fresh; print 'namespace Tiny
theorem control : 1 = 1 := rfl
theorem planted_kappa : 1 = 2 := noSuchName
theorem planted_rate : 1 = 3 := (rfl : 1 = 1)' > $D/Planted.lean; run "planted variant fails for another reason" REJECT
fresh; print 'theorem other (p : Prop) : p ∨ ¬p := Classical.em p
#print axioms other
theorem main_Join : 1 = 2 := sorryAx _ false' > $D/Join.lean; run "main theorem uses sorryAx, its print line removed" REJECT
