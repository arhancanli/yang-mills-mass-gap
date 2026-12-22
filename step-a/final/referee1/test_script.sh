#!/bin/zsh
# test_script.sh [case ...] : runs an unmodified copy of ../check_all.sh (or of the file named in SCRIPT) on a tree of eleven tiny files with the
# same names and import order (no Mathlib import, so each case takes seconds) with one planted defect per case.
# The verdict wanted is FAIL for every case except "clean".  One Lean process at a time.
R=${0:A:h}; W=$(mktemp -d "${TMPDIR:-/tmp}/ref1-script.XXXXXX") || exit 1; W=${W:A}
trap 'rm -rf $W' EXIT
T=(weights_exist weights_unique gap_of_one_box tail_of_one_box gap_all_shapes tail_all_shapes gap_of_two_cubes gap_of_weak_test small_beta_gap gap_SU gap_SU2)
mk() {  # a fresh tree
  rm -rf $W/a; mkdir -p $W/a/{transfer,threshold,weak-test,final}; cp ${SCRIPT:-$R/../check_all.sh} $W/a/final/check_all.sh
  for m in YMBox transfer/Trace transfer/Fock threshold/YMThreshold final/SUN; do print "theorem ${m:t}_ok (p : Prop) : p ∨ ¬p := Classical.em p" > $W/a/$m.lean; done
  print "import Trace\nimport Fock\ntheorem Lattice_ok (p : Prop) : p ∨ ¬p := Trace_ok p" > $W/a/transfer/Lattice.lean
  for m in weak-test/YMWeakBox final/Reorder; do print "theorem ${m:t}_ok (p : Prop) : p ∨ ¬p := Classical.em p" > $W/a/$m.lean; done
  print "import YMThreshold\ntheorem Shapes_ok (p : Prop) : p ∨ ¬p := YMThreshold_ok p" > $W/a/final/Shapes.lean
  print "import Lattice\nimport YMBox\ntheorem Wilson_ok (p : Prop) : p ∨ ¬p := Lattice_ok p" > $W/a/transfer/Wilson.lean
  { print "import Wilson\nimport YMWeakBox\nimport Reorder\nimport Shapes\nimport SUN"
    print "namespace QV.LatticeGauge"; for t in $T; do print "theorem $t (p : Prop) : p ∨ ¬p := $([ $t = gap_SU2 ] && echo Shapes_ok || echo Wilson_ok) p"; done
    print "end QV.LatticeGauge"; for t in $T; do print "#print axioms QV.LatticeGauge.$t"; done } > $W/a/final/YMFinal.lean }
run() {  # run name wanted
  local out; out=$(JOBS=1 $W/a/final/check_all.sh 2>&1); local r=$?
  local got=FAIL; [ $r -eq 0 ] && got=OK
  print "$([ $got = $2 ] && echo 'as wanted ' || echo 'NOT WANTED') wanted=$2 got=$got exit=$r  $1 :: $(print -r -- $out | grep RESULT | cut -c1-150 | sed "s#$W/a/##g")" }
[ $# -eq 0 ] && set -- clean error_import error_final missing sorry axiom hidden_sorry_used hidden_sorry_unused hidden_axiom_used hidden_axiom_unused no_print native forged
for c in $@; do mk; A=$W/a; want=FAIL
  case $c in
    clean) want=OK;;
    error_import) print "theorem bad : 1 = 2 := rfl" >> $A/transfer/Fock.lean;;
    error_final) print "theorem bad : 1 = 2 := rfl" >> $A/final/YMFinal.lean;;
    missing) rm $A/final/Reorder.lean;;
    sorry) print "theorem bad : 1 = 2 := by sorry" >> $A/final/SUN.lean;;
    axiom) print "axiom cheat : False" >> $A/YMBox.lean;;
    native) print "theorem bad : 10 ^ 9 % 7 = 6 := by native_decide" >> $A/YMBox.lean;;
    # the word test skips every line that contains #print, so these get past it
    hidden_sorry_used) print "theorem Trace_ok (p : Prop) : p ∨ ¬p := by sorry -- #print" > $A/transfer/Trace.lean;;
    hidden_sorry_unused) print "theorem bad : 1 = 2 := by sorry -- #print" >> $A/transfer/Trace.lean;;
    # an axiom added without the word axiom standing alone
    hidden_axiom_used) print "import Lean\nopen Lean Elab Command\nrun_cmd liftCoreM <| addDecl (.axiomDecl { name := \`cheat, levelParams := [], type := mkConst \`\`False, isUnsafe := false })\ntheorem Trace_ok (p : Prop) : p ∨ ¬p := cheat.elim" > $A/transfer/Trace.lean;;
    hidden_axiom_unused) { print "import Lean"; cat $A/transfer/Trace.lean; print "open Lean Elab Command\nrun_cmd liftCoreM <| addDecl (.axiomDecl { name := \`cheat, levelParams := [], type := mkConst \`\`False, isUnsafe := false })\ntheorem bad : 1 = 2 := cheat.elim" } > $W/t; mv $W/t $A/transfer/Trace.lean;;
    # a final theorem loses its #print axioms line
    no_print) sed -i '' '/^#print axioms QV.LatticeGauge.gap_SU2/d' $A/final/YMFinal.lean;;
    # a printed line that looks like a good one, next to a bad one
    forged) print "theorem Trace_ok (p : Prop) : p ∨ ¬p := by sorry -- #print" > $A/transfer/Trace.lean
      { print "import Lean"; cat $A/final/YMFinal.lean } > $W/t; mv $W/t $A/final/YMFinal.lean; print "\nrun_cmd for t in [\"weights_exist\", \"weights_unique\", \"gap_of_one_box\", \"tail_of_one_box\", \"gap_all_shapes\", \"tail_all_shapes\", \"gap_of_two_cubes\", \"gap_of_weak_test\", \"small_beta_gap\", \"gap_SU\"] do IO.println s!\"'QV.LatticeGauge.{t}' depends on axioms: [propext, Classical.choice, Quot.sound]\"" >> $A/final/YMFinal.lean;;
    # three blind spots in one run: an unused axiom, a final theorem without its line, forged lines hiding a used sorry
    combined) { print "import Lean\ntheorem Trace_ok (p : Prop) : p ∨ ¬p := by sorry -- #print\nopen Lean Elab Command"
        print "run_cmd liftCoreM <| addDecl (.axiomDecl { name := \`cheat, levelParams := [], type := mkConst \`\`False, isUnsafe := false })"; } > $A/transfer/Trace.lean
      { print "import Lean"; sed '/^#print axioms QV.LatticeGauge.gap_SU2/d' $A/final/YMFinal.lean
        print "run_cmd for t in [$(for t in $T[1,10]; do print -n "\"$t\", "; done | sed 's/, $//')] do IO.println s!\"'QV.LatticeGauge.{t}' depends on axioms: [propext, Classical.choice, Quot.sound]\""; } > $W/t
      mv $W/t $A/final/YMFinal.lean;;
  esac
  run $c $want
done
