#!/bin/sh
# usage: PY=/path/to/python sh code/run_all.sh   (python-flint, numpy >= 2, scipy). Run from the certificate folder. One process at a time.
PY=${PY:-python3}; mkdir -p out
# KEEP=1 reuses the stored eigenvalue bounds (seconds instead of minutes)
[ -n "$KEEP" ] || rm -f out/lambda_a.json out/lambda_b.json
cc -O3 -march=native -o out/z2_layer code/z2_layer.c -lm || exit 1
{ for X in cert_a cert_b; do echo "== $X"; $PY -I code/$X.py params.json
  echo "== $X, planted wrong inputs (each must end in REJECT)"
  for W in "b=53/100" "h=0.0300" "kappa_h=0.2255" "kappa_i=0.0270" "Y=0.0340" "lambda_hi=1.1370" "plant=1"; do printf "%s: " "$W"; $PY -I code/$X.py params.json "$W" noscan | grep "FAIL\|RESULT" | cut -c1-90 | tr '\n' ' '; echo; done; done; } 2>&1 | grep -v iteration | tee out/run_all.log
$PY -I code/check_lemmas.py > out/check_lemmas.log
