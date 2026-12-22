#!/bin/zsh
# test_script.sh [case ...] : runs an unmodified copy of ../check.sh (or of the file named in SCRIPT) on a tree of fifteen tiny
# files with the same names and import order, one planted defect per case.  Wanted: FAIL for every case except "clean".
# No Mathlib import, one Lean process at a time.
R=${0:A:h}; W=$(mktemp -d "${TMPDIR:-/tmp}/ref1-ladder.XXXXXX") || exit 1; W=${W:A}
trap 'rm -rf "${W:?}"' EXIT
em='(p : Prop) : p ∨ ¬p := '
mk() {  # mk folder : a fresh tree
  A=$1; mkdir -p $A/{transfer,threshold,weak-test,final,ladder}; cp ${SCRIPT:-$R/../check.sh} $A/ladder/check.sh
  for m in YMBox transfer/Trace transfer/Fock threshold/YMThreshold final/SUN weak-test/YMWeakBox final/Reorder; do
    print "theorem ${m:t}_ok ${em}Classical.em p" > $A/$m.lean; done
  print "import Trace\ntheorem Lattice_ok ${em}Trace_ok p" > $A/transfer/Lattice.lean
  print "import YMThreshold\ntheorem Shapes_ok ${em}YMThreshold_ok p" > $A/final/Shapes.lean
  print "import Lattice\ntheorem Wilson_ok ${em}Lattice_ok p" > $A/transfer/Wilson.lean
  print "import Wilson\nimport Shapes\ntheorem YMFinal_ok ${em}Wilson_ok p" > $A/final/YMFinal.lean
  local f n
  for f in Ladder LadderBox YMLadder; do
    { case $f in LadderBox) print "import Ladder";; YMLadder) print "import YMFinal\nimport LadderBox";; esac
      for n in $(sed -n 's/^#print axioms //p' $R/../$f.lean); do
        print "theorem $n ${em}$([ $f = YMLadder ] && echo YMFinal_ok || echo Classical.em) p\n#print axioms $n"; done } > $A/ladder/$f.lean
  done
  print "import Ladder\ntheorem control_ok : 1 = 1 := rfl\ntheorem planted_rate : 1 = 2 := rfl\ntheorem planted_size : 2 = 3 := rfl" > $A/ladder/Planted.lean }
run() {  # run name wanted
  local out r got=FAIL; out=$(JOBS=1 $A/ladder/check.sh 2>&1); r=$?; [ $r -eq 0 ] && got=OK
  print "$([ $got = $2 ] && echo 'as wanted ' || echo 'NOT WANTED') wanted=$2 got=$got exit=$r  $1 :: $(print -r -- $out | grep RESULT | cut -c1-130 | sed "s#$A/##g")" }
[ $# -eq 0 ] && set -- clean planted_true_1 planted_true_2 control_broken error_new error_old missing sorry hidden_sorry_unused no_print planted_typo
k=0
for c in $@; do k=$((k+1)); mk $W/$k; want=FAIL; L=$A/ladder
  case $c in
    clean) want=OK;;
    planted_true_1) sed -i '' 's/planted_rate : 1 = 2/planted_rate : 1 = 1/' $L/Planted.lean;;
    planted_true_2) sed -i '' 's/planted_size : 2 = 3/planted_size : 2 = 2/' $L/Planted.lean;;
    control_broken) sed -i '' 's/control_ok : 1 = 1/control_ok : 1 = 0/' $L/Planted.lean;;
    error_new) print "theorem bad : 1 = 2 := rfl" >> $L/LadderBox.lean;;
    error_old) print "theorem bad : 1 = 2 := rfl" >> $A/threshold/YMThreshold.lean;;
    missing) mv $A/final/Reorder.lean $A/final/Reorder.txt;;
    sorry) print "theorem bad : 1 = 2 := by sorry" >> $L/YMLadder.lean;;
    # the word test of the delivered script skips every line that contains #print
    hidden_sorry_unused) print "theorem bad : 1 = 2 := by sorry -- #print" >> $L/YMLadder.lean;;
    # the main theorem loses its #print axioms line
    no_print) sed -i '' '/^#print axioms QV.LatticeGauge.gap_of_transport$/d' $L/YMLadder.lean;;
    # planted_rate is true but its proof has a typing error, so the rejection means nothing
    planted_typo) sed -i '' 's/planted_rate : 1 = 2 := rfl/planted_rate : 1 = 1 := rfll/' $L/Planted.lean;;
  esac
  run $c $want
done
