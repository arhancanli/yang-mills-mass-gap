#!/bin/sh
# Runs everything. PYTHON must have python-flint and mpmath. Nothing compiled is left behind.
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cc -O2 -o "$T/enum" enum.c
"$T/enum" 2 12 > "$T/e2"; "$T/enum" 3 10 > "$T/e3"; cmp "$T/e2" enum2.txt; cmp "$T/e3" enum3.txt
"$PYTHON" -I shells.py 2 12 "$T/s2" > /dev/null; "$PYTHON" -I shells.py 3 10 "$T/s3" > /dev/null; cmp "$T/s2" shells2.json; cmp "$T/s3" shells.json
"$PYTHON" -I - "$T" <<'P'
import json
for js, tx in (('shells2.json', 'enum2.txt'), ('shells.json', 'enum3.txt')):
    a = {(0 if c == 'N' else int(c[1]), E, *[dict(l).get(n, 0) for n in range(1, 7)]): (m, s) for c, E, l, m, s in json.load(open(js))}
    b = {tuple(x[:8]): (x[8], x[9]) for x in (list(map(int, L.split())) for L in open(tx))}
    assert a == b; print('tables agree:', js, len(a), 'classes')
P
"$PYTHON" -I threshold.py > threshold.log; "$PYTHON" -I cert.py cover 0.77 0.0445 > cover.log; tail -1 cover.log
"$PYTHON" -I cert.py cover 0.75 0.0330 > cover_075.log; tail -1 cover_075.log
"$PYTHON" -I cert.py 0.5 0.65 0.7 0.75 0.77 0.78 > cert.log
"$PYTHON" -I cutoff.py > cutoff.log
"$PYTHON" -I check.py > check.log; grep -c rejected check.log; tail -1 check.log
