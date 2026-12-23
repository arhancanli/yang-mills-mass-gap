#!/bin/sh
# Referee's programs, one at a time, under 1 GB, about four minutes.  PYTHON must have python-flint, mpmath, numpy, scipy.  Compiled programs live in a temporary folder that is removed.
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; CC=${CC:-cc}; export PYTHONDONTWRITEBYTECODE=1; W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; P="$PYTHON -I -B"
$CC -O3 -ffp-contract=off -o "$W/ilayer" ../ilayer.c -lm; $CC -O3 -ffp-contract=off -DPLANT -o "$W/ilayerp" ../ilayer.c -lm; $CC -O3 -shared -fPIC -o "$W/kern.so" ../kern.c
X="$W $W/ilayer $W/kern.so $W/ilayerp"
{ $P own.py $X t 0.91 6; $P own.py $X t 0.91 6 1100; $P own.py $X t 0.91 6 2000; $P own.py $X z 1.82 8; $P own.py $X w 0.91 8; $P own.py $X y 0.91 10; } > own.log
$P checks.py $W $W/ilayer $W/kern.so > checks.log
grep -h RESULT own.log
