#!/usr/bin/env bash
# check.sh : fetch Mathlib, build the release and check it.  Usage: ./check.sh [--no-cache]
#
#   words    no source file contains sorry, axiom, native_decide or metaprogramming words
#   readme   the Lean code shown in README.md (the assumptions, the test, the final theorems) is the
#            code of the source files, letter for letter
#   cache    lake exe cache get: compiled Mathlib (--no-cache skips this step; use it when the
#            compiled Mathlib is already in .lake/packages)
#   build    lake build: every file compiles, and Lean reports no unfinished proof
#   axioms   scripts/CheckAxioms.lean reads the compiled files: every main theorem is there, and
#            every declaration rests on propext, Classical.choice and Quot.sound only
#   kernel   leanchecker (part of Lean) sends every declaration through the kernel again
#   planted  Lean rejects every planted variant in test/Planted*.lean, because its proof fails, and
#            accepts everything else in these files
#
# Prints one line per step, the axioms of the main theorems, and a RESULT line.  The exit code is 0
# only if every step passed.  The full output is in check.log.
# Needs elan (https://github.com/leanprover/elan), git and curl.
# Environment: LEAN_NUM_THREADS=n limits the number of files that are compiled at the same time.
# WAITMEM=20 (macOS only) compiles at most two files at a time and waits before each pair until
# memory_pressure reports 20 per cent of free memory.
set -u -o pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
LOG=check.log; : > $LOG
unset LEAN_PATH LEAN_SRC_PATH
say() { printf '%s\n' "$*" | tee -a $LOG; }
fail() { say "RESULT FAIL: $1"; exit 1; }
ok() { say "ok   $1 ($((SECONDS - T0)) s)"; T0=$SECONDS; }
T0=$SECONDS; CACHE=1; export WAITMEM=${WAITMEM:-0}
for a in "$@"; do
  case $a in --no-cache) CACHE=0 ;; *) fail "unknown option $a" ;; esac
done
wait_mem() {
  [ "$WAITMEM" -gt 0 ] && command -v memory_pressure > /dev/null || return 0
  while [ "$(memory_pressure | tail -1 | grep -oE '[0-9]+')" -lt "$WAITMEM" ]; do sleep 20; done
}
export -f wait_mem
command -v lake > /dev/null || PATH="$HOME/.elan/bin:$PATH"
command -v lake > /dev/null || fail "lake not found; install elan first"

VERSION=$(lake env lean --version 2>> $LOG) || fail "Lean does not start"
say "$(date '+%Y-%m-%d %H:%M %z')  $VERSION"
say "Mathlib $(sed -n 's/^rev = "\(.*\)"$/\1/p' lakefile.toml)"
case $VERSION in *"version 4.33.1,"*) ;; *) fail "this is not Lean 4.33.1" ;; esac

FILES=$(find LatticeGap.lean LatticeGap ContinuumGap.lean ContinuumGap -name '*.lean' | LC_ALL=C sort)
MODULES=$(printf '%s\n' "$FILES" | sed 's/\.lean$//; s,/,.,g')
COUNT=$(printf '%s\n' "$FILES" | wc -l | tr -d ' ')

# words (the comments are searched too)
WORDS='sorry|sorryAx|admit|native_decide|axiom|axiomDecl|addDecl|unsafe|partial|implemented_by|extern'
WORDS="$WORDS|skipKernelTC|run_cmd|run_elab|run_meta|#eval|macro|macro_rules|elab|elab_rules|initialize"
BAD=$(grep -nwE "$WORDS" $FILES)
[ $? -le 1 ] || fail "the source files cannot be read"
[ -z "$BAD" ] || fail "forbidden word: $BAD"
for r in LatticeGap ContinuumGap; do
  [ -z "$(grep -vE "^import $r\.[A-Za-z0-9]+$" $r.lean)" ] || fail "$r.lean may only have import lines"
done
ok "words    $COUNT source files"

# readme: block FILE prints the code block after the line "<!-- FILE NAME -->" of README.md
block() { awk -v m="<!-- $1 $2 -->" '$0 == m {f = 1; next} f && /^```lean$/ {g = 1; next}
  f && /^```$/ {exit} g' README.md; }
shown() {  # shown FILE NAME [NEXT]: the block is in FILE; NEXT is the line that must follow it
  local b t; b=$(block "$1" "$2"); t=$(cat "$1")
  [ -n "$b" ] || fail "README.md does not show $2"
  [ $# -eq 2 ] || b="$b"$'\n\n'"$3"$'\n'
  case "$t" in *"$b"*) ;; *) fail "README.md does not show $2 as it is in $1" ;; esac
}
shown ContinuumGap/Join.lean Construction "namespace Construction"
shown ContinuumGap/Limit.lean TimeOrdered "namespace TimeOrdered"
shown ContinuumGap/Gap58.lean BoxTest058
shown ContinuumGap/Gap58.lean mass_gap_of_test_058
shown ContinuumGap/Frequent.lean mass_gap_of_frequent_test_058
ok "readme   the assumptions, the test and the final theorems are shown as in the source files"

if [ $CACHE -eq 1 ]; then
  # a single failed download makes the command fail; the next try fetches only what is missing
  for try in 1 2 3 4; do
    [ $try -le 3 ] || fail "lake exe cache get (see check.log)"
    lake exe cache get >> $LOG 2>&1 && break
  done
  ok "cache    compiled Mathlib, try $try"
else
  say "--   cache    skipped (--no-cache)"
fi

B=check.build.tmp; : > $B; r=0
if [ "$WAITMEM" -gt 0 ]; then
  # two files at a time, in the order of the imports
  ORDER=$(for f in $FILES; do
    m=$(printf '%s' "${f%.lean}" | tr / .); echo "$m $m"
    sed -nE "s/^import ((LatticeGap|ContinuumGap)\..*)$/\1 $m/p" "$f"
  done | tsort) || fail "the imports have a cycle"
  printf '%s\n' $ORDER | xargs -n 2 bash -c 'wait_mem; lake build "$@" || exit 255' build >> $B 2>&1 || r=1
fi
[ $r -ne 0 ] || lake build >> $B 2>&1 || r=1
cat $B >> $LOG
grep -q 'declaration uses' $B; u=$?
grep -E '^(error|✖)' $B | head -20
rm -f $B
[ $r -eq 0 ] || fail "lake build (see check.log)"
[ $u -eq 1 ] || fail "a file has an unfinished proof (see check.log)"
ok "build    lake build"

wait_mem
lake env lean --run scripts/CheckAxioms.lean $MODULES 2>&1 | tee -a $LOG
[ ${PIPESTATUS[0]} -eq 0 ] || fail "axiom check"
ok "axioms   $COUNT compiled files"

# One process for each file, two at a time.  The two root files are left out: they have import lines
# only (checked above), and leanchecker would take their names to mean all files at once.
replay() { wait_mem; lake env leanchecker "$1"; local r=$?; [ $r -eq 0 ] || { echo "leanchecker: exit $r on $1"; return 1; }; }
export -f replay
printf '%s\n' $MODULES | grep -vxE 'LatticeGap|ContinuumGap' | xargs -n 1 -P 2 bash -c 'replay "$0"' >> $LOG 2>&1 ||
  fail "$(grep '^leanchecker: exit' $LOG | tr '\n' ' ')(see check.log)"
ok "kernel   leanchecker on $((COUNT - 2)) compiled files"

# Every planted theorem must have an error, and nothing else in these files.  Only a failed proof
# counts: any other error (a misspelt name, a syntax error) would mean that the rejection says nothing.
PLANTED='Planted:planted_rate,planted_size Planted058:planted_070,planted_one,planted_table
  PlantedLimit:planted_kappa,planted_rate PlantedSlab:planted_order,planted_time
  PlantedGap58:planted_rate_058,planted_units PlantedFrequent:planted_one_period'
KINDS='linarith failed|Type mismatch|Application type mismatch|unsolved goals|Not a definitional equality|Tactic `decide` failed'
np=0
for e in $PLANTED; do
  f=${e%%:*}; want=${e#*:}; P=test/$f.lean
  have=$(sed -nE 's/^theorem (planted_[A-Za-z0-9_]*).*/\1/p' $P | paste -sd, -)
  [ "$have" = "$want" ] || fail "$P has the planted variants $have and should have $want"
  wait_mem
  OUT=$(lake env lean $P 2>&1); r=$?
  printf '%s\n' "$OUT" >> $LOG
  [ $r -ne 0 ] || fail "$P compiles"
  ERR=$(printf '%s\n' "$OUT" | grep -E "$f\.lean:[0-9]+:[0-9]+: error")
  ODD=$(printf '%s\n' "$ERR" | grep -vE ": error: ($KINDS)" | head -1)
  [ -z "$ODD" ] || fail "planted variants, wrong kind of error: $ODD"
  # the names of the declarations that contain the errors; "other" for everything not planted
  HIT=$( { grep -nE '^[^ ]' $P | sed -E 's/^([0-9]+):theorem (planted_[A-Za-z0-9_]*).*/\1 \2/; t
      s/^([0-9]+):.*/\1 other/'; printf '%s\n' "$ERR" | sed -E 's/^.*\.lean:([0-9]+):.*/\1 ERROR/'; } |
    sort -s -n -k1,1 | awk '$2 == "ERROR" {print d; next} {d = $2}' | sort -u | paste -sd, -)
  [ "$HIT" = "$(printf '%s' "$want" | tr , '\n' | sort -u | paste -sd, -)" ] ||
    fail "$P: errors in ${HIT:-nothing}, should be in $want"
  np=$((np + $(printf '%s' "$want" | tr , '\n' | grep -c .)))
done
ok "planted  all $np planted variants rejected, everything else in the test files accepted"

say "RESULT OK: $COUNT files; all declarations use propext, Classical.choice, Quot.sound only"
