#!/bin/sh
# usage, from this folder: PY=/path/to/python sh run_ref.sh   (numpy >= 2, scipy, mpmath, a C compiler). About 5 minutes, below 2 GB, one process at a time.
# Compiled programs go to a temporary folder that is removed at the end.
PY=${PY:-python3}; B=$(mktemp -d); C="cc -O3 -march=native"
$C -o $B/l3 lemma3_full.c -lm; $C -o $B/zt z2_touch.c -lm; $C -o $B/cw cw223.c; $C -o $B/zl ../code/z2_layer.c -lm
{ echo "== third_check"; $PY -I third_check.py ../params.json
echo "== third_check, planted wrong inputs"
for x in b=53/100 b=517/1000 h=0.0300 kappa_h=0.2255 kappa_i=0.0270 Y=0.0340 A=0.0735 tau=0.285 T=65000; do echo "$x: $($PY -I third_check.py ../params.json $x noscan | grep 'FAIL\|RESULT' | cut -c1-60 | tr '\n' ' ')"; done
echo "== lemma3_full"; for p in 1 2 0; do $B/l3 $p 0.3008750 0.0375; $B/l3 $p 0.5 0.1; $B/l3 $p 0.7 0.02; done
echo "== eigen_small"; $PY -I eigen_small.py $($B/zl 2 2 2 14 0 0.328 | sed 's/.*\[\(.*\), \(.*\)\].*/\1 \2/')
echo "== cw223"; $PY -I eigen_small.py --slice223 | $B/cw 0.328 12
echo "== z2_touch"; $B/zt 3 0.29 60000 3; $B/zt 4 0.29 40000 1; $B/zt 6 0.29 8000 2
echo "== su2_tests"; $PY -I su2_tests.py
echo "== extra"; $PY -I extra.py ../params.json; } > results.log 2>&1
rm -rf $B
