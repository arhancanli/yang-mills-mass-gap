#!/bin/sh
# Runs everything of this version. PYTHON must have python-flint, mpmath, numpy, scipy. About 45 minutes on one core; peak 1.8 GB; one process at a time (guard.sh).
# Compiled programs and tables live in a temporary folder and are removed; only the small sums_*.json, corr_*.json, z442_*.json and the logs are kept in data/.
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; export PYTHONDONTWRITEBYTECODE=1 WAIT_MIN=${WAIT_MIN:-20}; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; CC=${CC:-cc}; D=data; mkdir -p $D
$CC -O3 -o "$T/layer" layer.c -lm; $CC -O3 -DZ2 -o "$T/layerz" layer.c -lm 2>/dev/null; $CC -O3 -DPLANT -o "$T/layerp" layer.c -lm; G="./guard.sh $T"; P="$PYTHON -I -B"
$G $P test3.py "$T/t" "$T/layer" "$T/layerz" "$T/layerp" 2>/dev/null | grep -v "^  [FV]" > test3.log; tail -1 test3.log
NODES="0.85 0.865 0.88 0.89 0.9 0.905 0.91"
if [ "$1" != "quick" ]; then for x in "0.85 1.7" "0.865 1.73" "0.88 1.76" "0.89 1.78" "0.9 1.8" "0.905 1.81" "0.91 1.82" "0.92 1.84" "0.95 1.9" "1.0 2.0"; do set -- $x
  $G $P slice3.py $2 "$T/r" "$T/layer" 8 2 11; $G $P slice3.py $1 "$T/r" "$T/layer" 10 1 9; $G $P boxes3.py $1 "$T/r" "$T/layer"; done; $G $P boxes3.py z442 "$T/r" "$T/layer" 0.86 0.94 0.97; cp "$T"/r/*.json $D/; fi
$G $P cert3.py $D 0.85 0.865 0.88 0.89 0.9 0.905 0.91 0.92 0.95 1.0 > cert3.log; $G $P cert3.py cover $D 0.0445 $NODES > cover3.log; tail -1 cover3.log
$G $P verify3.py $D 0.0445 $NODES > verify3.log; tail -1 verify3.log; $G $P verify3.py $D 0.0445 0.9 plant >> verify3.log
