#!/bin/sh
# Referee programs. PYTHON needs numpy, scipy, mpmath. Compiled programs live in a temporary folder that is removed at the end.
# ./run_all.sh       : everything except the Monte Carlo (reads ov.log and mc_boxes.log), about 1.5 minutes
# ./run_all.sh mc    : also repeats the Monte Carlo (about 10 minutes of processor time, one process) and writes new logs
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cc -O3 -o "$T/tables" tables.c -lm; "$T/tables" 2 12 | sort > "$T/t2"; "$T/tables" 3 10 | sort > "$T/t3"
sort ../enum2.txt | sed 's/ *$//' | cmp - "$T/t2"; sort ../enum3.txt | sed 's/ *$//' | cmp - "$T/t3"; echo "tables agree in all $(cat "$T/t2" "$T/t3" | wc -l) classes"
if [ "$1" = mc ]; then
  cc -O3 -o "$T/lat" lat.c -lm; cc -O3 -o "$T/ov" ov.c -lm; export LAT="$T/lat"
  for a in "0.77 8000000" "0.4 8000000" "1.54 6000000"; do set -- $a; echo "coupling $1 sweeps $2"; "$T/ov" $1 $2 11; done > ov.log
  { "$PYTHON" -I run_mc.py 0.77 1 z222 z2222 z4222 slab222 tw1 tw3 tw7; "$PYTHON" -I run_mc.py 0.77 0.3 z4444 z2444; "$PYTHON" -I run_mc.py 0.77 0.4 tw422 tw442
    "$PYTHON" -I run_mc.py 0.77 0.5 slab444 z4422; SEED=2 "$PYTHON" -I run_mc.py 0.77 0.6 slab444; SEED=3 "$PYTHON" -I run_mc.py 0.6 0.2 z2444 z4444; } > mc_boxes.log
fi
"$PYTHON" -I bounds_ref.py "$T" > bounds_ref.log; "$PYTHON" -I compare.py "$T" > compare.log; "$PYTHON" -I z2.py > z2.log; "$PYTHON" -I lemma2.py > lemma2.log; "$PYTHON" -I threshold_ref.py > threshold_ref.log
tail -qn 1 compare.log z2.log lemma2.log threshold_ref.log
