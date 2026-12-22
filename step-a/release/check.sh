#!/usr/bin/env bash
# check.sh : fetch Mathlib, build the release and check it.  Usage: ./check.sh [--no-cache]
#
#   words    no source file contains sorry, axiom, native_decide or metaprogramming words
#   cache    lake exe cache get: compiled Mathlib (--no-cache skips this step; use it when the
#            compiled Mathlib is already in .lake/packages)
#   build    lake build: every file compiles, and Lean reports no unfinished proof
#   axioms   scripts/CheckAxioms.lean reads the compiled files: every main theorem is there, and
#            every declaration rests on propext, Classical.choice and Quot.sound only
#   kernel   leanchecker (part of Lean) sends every declaration through the kernel again
#   planted  Lean rejects both false variants in test/Planted.lean, because their proofs fail
#
# Prints one line per step, the axioms of the main theorems, and a RESULT line.  The exit code is 0
# only if every step passed.  The full output is in check.log.
# Needs elan (https://github.com/leanprover/elan), git and curl.  LEAN_NUM_THREADS=n limits the
# number of files that are compiled at the same time.
set -u -o pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
LOG=check.log; : > $LOG
unset LEAN_PATH LEAN_SRC_PATH
say() { printf '%s\n' "$*" | tee -a $LOG; }
fail() { say "RESULT FAIL: $1"; exit 1; }
ok() { say "ok   $1 ($((SECONDS - T0)) s)"; T0=$SECONDS; }
T0=$SECONDS; CACHE=1
for a in "$@"; do
  case $a in --no-cache) CACHE=0 ;; *) fail "unknown option $a" ;; esac
done
command -v lake > /dev/null || PATH="$HOME/.elan/bin:$PATH"
command -v lake > /dev/null || fail "lake not found; install elan first"

VERSION=$(lake env lean --version 2>> $LOG) || fail "Lean does not start"
say "$(date '+%Y-%m-%d %H:%M %z')  $VERSION"
say "Mathlib $(sed -n 's/^rev = "\(.*\)"$/\1/p' lakefile.toml)"
case $VERSION in *"version 4.33.1,"*) ;; *) fail "this is not Lean 4.33.1" ;; esac

FILES=$(find LatticeGap.lean LatticeGap -name '*.lean' | LC_ALL=C sort)
MODULES=$(printf '%s\n' "$FILES" | sed 's/\.lean$//; s,/,.,g')
COUNT=$(printf '%s\n' "$FILES" | wc -l | tr -d ' ')

# words (the comments are searched too)
WORDS='sorry|sorryAx|admit|native_decide|axiom|axiomDecl|addDecl|unsafe|partial|implemented_by|extern'
WORDS="$WORDS|skipKernelTC|run_cmd|run_elab|run_meta|#eval|macro|macro_rules|elab|elab_rules|initialize"
BAD=$(grep -nwE "$WORDS" $FILES)
[ $? -le 1 ] || fail "the source files cannot be read"
[ -z "$BAD" ] || fail "forbidden word: $BAD"
[ -z "$(grep -vE '^import LatticeGap\.[A-Za-z]+$' LatticeGap.lean)" ] || fail "LatticeGap.lean may only have import lines"
ok "words    $COUNT source files"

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

lake build > check.build.tmp 2>&1; r=$?
cat check.build.tmp >> $LOG
grep -q 'declaration uses' check.build.tmp; u=$?
grep -E '^(error|✖)' check.build.tmp | head -20
rm -f check.build.tmp
[ $r -eq 0 ] || fail "lake build (see check.log)"
[ $u -eq 1 ] || fail "a file has an unfinished proof (see check.log)"
ok "build    lake build"

lake env lean --run scripts/CheckAxioms.lean $MODULES 2>&1 | tee -a $LOG
[ ${PIPESTATUS[0]} -eq 0 ] || fail "axiom check"
ok "axioms   $COUNT compiled files"

# One process for each file, two at a time.  LatticeGap itself is left out: it has import lines only
# (checked above), and leanchecker would take the name to mean all files at once.
replay() { lake env leanchecker "$1"; local r=$?; [ $r -eq 0 ] || { echo "leanchecker: exit $r on $1"; return 1; }; }
export -f replay
printf '%s\n' $MODULES | grep -vx LatticeGap | xargs -n 1 -P 2 bash -c 'replay "$0"' >> $LOG 2>&1 ||
  fail "$(grep '^leanchecker: exit' $LOG | tr '\n' ' ')(see check.log)"
ok "kernel   leanchecker on $((COUNT - 1)) compiled files"

# Both planted theorems must have an error, and nothing before them.  Only a failed proof counts: any
# other error (a misspelt name, a syntax error) would mean that the rejection says nothing.
P=test/Planted.lean
OUT=$(lake env lean $P 2>&1); r=$?
printf '%s\n' "$OUT" >> $LOG
KINDS='linarith failed|Type mismatch|unsolved goals|Not a definitional equality'
ODD=$(printf '%s\n' "$OUT" | grep -E 'Planted\.lean:[0-9]+:[0-9]+: error' | grep -vE ": error: ($KINDS)" | head -1)
[ -z "$ODD" ] || fail "planted variants, wrong kind of error: $ODD"
p1=$(grep -n '^theorem planted_rate' $P | cut -d: -f1)
p2=$(grep -n '^theorem planted_size' $P | cut -d: -f1)
e0=0; e1=0; e2=0
for l in $(printf '%s\n' "$OUT" | grep -oE 'Planted\.lean:[0-9]+:[0-9]+: error' | cut -d: -f2); do
  if [ "$l" -lt "$p1" ]; then e0=$((e0 + 1)); elif [ "$l" -lt "$p2" ]; then e1=$((e1 + 1)); else e2=$((e2 + 1)); fi
done
[ $r -ne 0 ] && [ $e0 -eq 0 ] && [ $e1 -gt 0 ] && [ $e2 -gt 0 ] ||
  fail "planted variants (errors before: $e0, in planted_rate: $e1, in planted_size: $e2)"
ok "planted  both false variants rejected"

say "RESULT OK: $COUNT files; all declarations use propext, Classical.choice, Quot.sound only"
