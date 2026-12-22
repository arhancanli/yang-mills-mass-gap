#!/bin/sh
# usage: PY=/path/to/python BIN=/some/temporary/folder sh code/run_all.sh [part ...]     run from the folder of CERTIFICATE2.md
# parts: a b1 b2 b3 plants_a plants_b lemmas (all of them if none is given). Needs python-flint, numpy >= 2, scipy and a C compiler. About 25 minutes, 1 GB.
PY=${PY:-python3}; BIN=${BIN:-$(mktemp -d)}; mkdir -p "$BIN" out
for f in even_sets_a helical_a helical_b star_max_a star_max_b; do [ -x "$BIN/$f" ] || cc -O3 -march=native -o "$BIN/$f" code/$f.c -lm || exit 1; done
[ $# -gt 0 ] || set -- a b1 b2 b3 plants_a plants_b lemmas
for part in "$@"; do case $part in
 a) for i in 1 2 3; do $PY -I code/cert2_a.py params$i.json "$BIN"; done > out/program_a.log 2>&1; grep RESULT out/program_a.log;;
 b1|b2|b3) i=${part#b}; $PY -I code/cert2_b.py params$i.json "$BIN" > out/program_b_$i.log 2>&1; grep RESULT out/program_b_$i.log;;
 plants_a|plants_b) x=${part#plants_}
   { for w in "b=7/10" "pi_d=0.041" "pi=0.058" "rho=0.9850 rplus=1.0235" "P=0.01150 skip_site=1" "psi1=0.002143 skip_site=1" "rplus=1.0216 skip_site=1" "wH=0.13 skip_site=1" "nu=0.0009 skip_site=1" "T=65536 skip_site=1" "plant=1 skip_site=1"; do
     printf "%s: " "$w"; $PY -I code/cert2_$x.py params1.json "$BIN" $w skip_small=1 | grep "FAIL\|RESULT" | cut -c1-80 | tr '\n' ' '; echo; done; } > out/planted_$x.log 2>&1; cat out/planted_$x.log;;
 lemmas) $PY -I code/check_lemmas2.py > out/check_lemmas2.log 2>&1; cat out/check_lemmas2.log;;
esac; done
