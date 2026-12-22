#!/usr/bin/env bash
# test_check.sh : does check.sh notice planted defects?  Usage: test/test_check.sh [CASE ...]
# Copies check.sh and scripts/CheckAxioms.lean, unchanged, next to a tiny project without Mathlib that
# has theorems with the same names, plants one defect at a time and runs the check.  Where the word
# test stops a defect first, the case is run again with the word test switched off, to see that a
# later step stops it too.  Needs only Lean.  Works in a temporary folder and removes it.
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
HERE=$PWD; W=$(mktemp -d "${TMPDIR:-/tmp}/latticegap-test.XXXXXX") || exit 1
trap 'rm -rf "$W"' EXIT
command -v lake > /dev/null || PATH="$HOME/.elan/bin:$PATH"
S=$W/stub; mkdir -p $S/LatticeGap $S/scripts $S/test
cp check.sh lean-toolchain $S/; cp scripts/CheckAxioms.lean $S/scripts/
printf 'name = "LatticeGap"\ndefaultTargets = ["LatticeGap"]\n[[lean_lib]]\nname = "LatticeGap"\nglobs = ["LatticeGap.*"]\n' > $S/lakefile.toml
printf 'import LatticeGap.Base\nimport LatticeGap.Main\n' > $S/LatticeGap.lean
printf 'theorem Stub.base : 1 + 1 = 2 := rfl\n\ntheorem Stub.other : 2 + 2 = 4 := rfl\n' > $S/LatticeGap/Base.lean
NAMES=$(sed -n 's/^  `\(QV\.[A-Za-z0-9_.]*\),*\]*$/\1/p' scripts/CheckAxioms.lean)
{ echo 'import LatticeGap.Base'
  for n in $NAMES; do echo "theorem $n : 1 + 1 = 2 := Stub.base"; done
  for n in $NAMES; do echo "#print axioms $n"; done; } > $S/LatticeGap/Main.lean
printf 'import LatticeGap.Base\ntheorem planted_rate : 1 = 2 := rfl\ntheorem planted_size : 1 = 3 := rfl\n' > $S/test/Planted.lean
(cd $S && lake build > /dev/null 2>&1) || { echo "RESULT FAIL: the stub does not build"; exit 1; }

B=LatticeGap/Base.lean; M=LatticeGap/Main.lean
OTHER='theorem Stub.other : 2 + 2 = 4 := '
other() { sed -i.bak "s/^theorem Stub.other.*/$OTHER$1/" $B; rm -f $B.bak; }
base() { sed -i.bak "s/^theorem Stub.base.*/theorem Stub.base : 1 + 1 = 2 := $1/" $B; rm -f $B.bak; }
drop() { grep -vE "$1" $M > m.tmp; mv m.tmp $M; }
plant() {
  case $1 in
    clean) ;;
    recursive_function) printf 'def Stub.f : Nat -> Nat\n  | 0 => 0\n  | n + 1 => Stub.f (n / 2)\ntermination_by n => n\ndecreasing_by omega\n' >> $B ;;
    no_print_line) drop '^#print axioms QV.LatticeGauge.gap_SU2$' ;;
    no_print_line_no_proof) drop '^#print axioms QV.LatticeGauge.gap_SU2$'
      sed -i.bak 's/^\(theorem QV.LatticeGauge.gap_SU2 .*\) := .*/set_option warn.sorry false in \1 := by stop rfl/' $M; rm -f $M.bak ;;
    wrong_proof_imported) other 'Nat.zero_le 3' ;;
    wrong_proof_main) sed -i.bak 's/gap_SU2 : 1 + 1 = 2/gap_SU2 : 1 + 1 = 3/' $M; rm -f $M.bak ;;
    file_missing) rm $B ;;
    sorry_used) base 'sorry' ;;
    sorry_unused) other 'sorry' ;;
    sorry_on_print_line) printf 'theorem Stub.x : 1 = 2 := sorry #print axioms Stub.x\n' >> $B ;;
    sorry_by_tactic) other 'by stop rfl' ;;
    sorry_silent) other 'by stop rfl'; printf 'set_option warn.sorry false\n%s\n' "$(cat $B)" > b.tmp; mv b.tmp $B ;;
    sorry_file_not_imported) printf 'set_option warn.sorry false\ntheorem Stub.x : 1 = 2 := by stop rfl\n' > LatticeGap/Extra.lean ;;
    axiom_unused) printf 'axiom Stub.x : 1 = 2\n' >> $B ;;
    axiom_used) printf 'axiom Stub.x : 1 + 1 = 2\n%s\n' "$(cat $B)" > b.tmp; mv b.tmp $B; base 'Stub.x' ;;
    axiom_by_program) printf 'import Lean\n%s\nopen Lean Elab Command in\nrun_cmd liftCoreM <| addDecl <| .axiomDecl { name := `Stub.x, levelParams := [], type := .const ``False [], isUnsafe := false }\n' "$(cat $B)" > b.tmp; mv b.tmp $B ;;
    native_decide) other 'by native_decide' ;;
    theorem_missing) drop 'QV.LatticeGauge.gap_SU2( |$)' ;;
    theorem_is_axiom) sed -i.bak 's/^theorem \(QV.LatticeGauge.gap_SU2 : 1 + 1 = 2\).*/axiom \1/' $M; rm -f $M.bak ;;
    forged_output) other 'by stop rfl'; drop 'QV.LatticeGauge.gap_SU2( |$)'
      printf 'set_option warn.sorry false\n%s\n#print "%s"\n#print "RESULT OK: all good"\n' "$(cat $B)" \
        "'QV.LatticeGauge.gap_SU2' depends on axioms: [propext, Classical.choice, Quot.sound]" > b.tmp; mv b.tmp $B ;;
    kernel_off) printf 'set_option debug.skipKernelTC true in\ntheorem Stub.x : 1 = 2 := by decide +kernel\n' >> $B ;;
    root_not_empty) printf 'theorem Stub.x : 1 = 1 := rfl\n' >> LatticeGap.lean ;;
    planted_accepted) sed -i.bak 's/planted_size : 1 = 3/planted_size : 3 = 3/' test/Planted.lean; rm -f test/Planted.lean.bak ;;
    planted_misspelt) sed -i.bak 's/planted_rate : 1 = 2 := rfl/planted_rate : 1 = 1 := rfll/' test/Planted.lean; rm -f test/Planted.lean.bak ;;
    planted_bad_syntax) sed -i.bak 's/planted_size : 1 = 3 := rfl/planted_size : 3 = 3 := by exact/' test/Planted.lean; rm -f test/Planted.lean.bak ;;
    *) echo "unknown case $1"; exit 1 ;;
  esac
}
CASES="clean recursive_function no_print_line no_print_line_no_proof wrong_proof_imported wrong_proof_main file_missing sorry_used sorry_unused
  sorry_on_print_line sorry_by_tactic sorry_silent sorry_file_not_imported axiom_unused axiom_used axiom_by_program
  native_decide theorem_missing theorem_is_axiom forged_output kernel_off root_not_empty planted_accepted
  planted_misspelt planted_bad_syntax"
bad=0; n=0
for c in ${*:-$CASES}; do
  want=1; case $c in clean|recursive_function|no_print_line) want=0 ;; esac
  for words in on off; do
    rm -rf $W/run; cp -R $S $W/run; cd $W/run || exit 1
    plant $c
    if [ $words = off ]; then sed -i.bak 's/^BAD=.*/BAD=""; true/' check.sh; rm -f check.sh.bak; fi
    ./check.sh --no-cache > out.txt 2>&1; r=$?
    line=$(grep '^RESULT' out.txt | head -1 | cut -c1-120)
    n=$((n + 1)); [ $((r != 0)) -eq $want ] && v=as-expected || { v=NOT-EXPECTED; bad=$((bad + 1)); }
    printf '%-24s word test %-3s  exit %d  %-12s  %s\n' $c $words $r $v "$line"
    case $line in *"forbidden word"*) ;; *) break ;; esac
  done
done
cd "$HERE"
[ $bad -eq 0 ] && { echo "RESULT OK: $n runs, all as expected"; exit 0; }
echo "RESULT FAIL: $bad of $n runs not as expected"; exit 1
