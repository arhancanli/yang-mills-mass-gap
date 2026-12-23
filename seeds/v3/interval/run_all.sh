#!/bin/sh
# Repeats everything of this folder.  PYTHON must have python-flint, mpmath, numpy, scipy.  One process at a time through ../guard.sh (cap 2 GB); about one hour on a loaded laptop.
# usage: run_all.sh build | node b | extra | cert | planted | collect | (nothing: all of them).   Compiled programs and tables live in WORK (default: a temporary folder, removed at the end).
set -e
cd "$(dirname "$0")"; PYTHON=${PYTHON:-python3}; export PYTHONDONTWRITEBYTECODE=1 WAIT_MIN=${WAIT_MIN:-8} RUN_GB=2; if [ -z "$WORK" ]; then WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT; fi
T=$WORK; CC=${CC:-cc}; P="$PYTHON -I -B"; D=$T/d; mkdir -p "$D/s2"; G="../guard.sh $T $P"; NODES="0.85 0.865 0.88 0.89 0.9 0.905 0.91"
# run one program, keep its output as a log; an error stops the script
one() { L=$1; shift; if "$@" > "$D/$L.log" 2> "$D/$L.err"; then tail -1 "$D/$L.log"; else cat "$D/$L.log" "$D/$L.err"; echo "FAILED $L"; exit 1; fi; }
build() { $P mk_ilayer.py; $CC -O3 -ffp-contract=off -o "$T/ilayer" ilayer.c -lm; $CC -O3 -ffp-contract=off -DPLANT -o "$T/ilayerp" ilayer.c -lm; $CC -O3 -shared -fPIC -o "$T/kern.so" kern.c; $CC -O3 -shared -fPIC -o "$T/second.so" second.c -lm; $CC -O3 -o "$T/layer" ../layer.c -lm; }
node() { x=$1; case $x in 0.85) y=1.7;; 0.865) y=1.73;; 0.88) y=1.76;; 0.89) y=1.78;; 0.9) y=1.8;; 0.905) y=1.81;; 0.91) y=1.82;; 0.92) y=1.84;; *) exit 1;; esac
  one islice_$y $G islice.py $y $D $T/ilayer $T/kern.so 8 2 11; one islice_$x $G islice.py $x $D $T/ilayer $T/kern.so 10 1 9; one iboxes_$x $G iboxes.py $x $D $T/ilayer $T/kern.so
  one second_$y $G second.py $y $D $T/second.so 2 11; one second_$x $G second.py $x $D $T/second.so 1 9; one rings_$x $G second_rings.py $x $D $T/second.so; one compare_$y $P compare.py $y $D ../data; one compare_$x $P compare.py $x $D ../data; }
extra() { for b in 0.86 0.94 0.97; do one torus_$b $G iboxes.py z442 $D $T/ilayer $T/kern.so $b; one ringz_$b $G second_rings.py $b $D $T/second.so z; done; one tables $G tables.py 0.91 $T/t $T/ilayer $T/kern.so $T/layer $T/second.so; $G tailtest.py $T/second.so > $D/tailtest.log 2> $D/tailtest.err || true; tail -1 $D/tailtest.log; }
cert() { one old1 $G ../../v2/cert2.py cover 0.85 0.0445; one old2 $G check_old.py; one finalA $G final.py A $D 0.0445 $NODES; one finalB $G final.py B $D 0.0445 $NODES; one finalB1 $G final.py B1 $D 0.0445 $NODES; }
# wrong inputs: the program must stop with a line REJECTED; anything else is counted as a failure
no() { if "$@" > $D/no.tmp 2>&1; then echo "   ACCEPTED: FAILURE"; F=1; elif grep -q REJECTED $D/no.tmp; then grep REJECTED $D/no.tmp | tail -1 | sed 's/^/   /'; else echo "   stopped without a rejection: FAILURE"; tail -2 $D/no.tmp; F=1; fi; }
count() { $P -c "import json,sys; c=json.load(open(sys.argv[1]))['col']; print('   states with E = 4, 6, 8, 10:', *(int(c['000_%d' % E][3]) for E in (4,6,8,10)), '(right: 54 368 6423 74712)')" $1; }
planted() { F=0; Q=$T/p; rm -rf $Q; mkdir -p $Q/s2; cp $D/*.json $Q/; cp $D/s2/*.json $Q/s2/
  echo "wrong sign of the 6j symbol {1/2 1/2 1; 1/2 1/2 1}, first program:"; no $G islice.py 1.7 $T/p1 $T/ilayerp $T/kern.so 8 2 11
  echo "the same sign, second program:"; no $G second.py 0.85 $T/p1 $T/second.so 1 9 plant
  echo "one state (vertical spin 1) dropped, first program, read by the final program A:"; $G islice.py 0.85 $Q $T/ilayer $T/kern.so 10 0 9 drop > /dev/null 2>&1; count $Q/sums_0.85.json; no $G final.py A $Q 0.0445 $NODES
  echo "one state dropped, second program, read by the final program B:"; $G second.py 0.85 $Q $T/second.so 1 9 drop > /dev/null 2>&1; count $Q/second_0.85.json; no $G final.py B $Q 0.0445 $NODES
  echo "one cell left out, A:"; no $G final.py A $D 0.0445 $NODES gap; echo "one cell left out, B:"; no $G final.py B $D 0.0445 $NODES gap
  echo "b up to 0.92 with the same threshold, A:"; no $G final.py A $D 0.0445 $NODES 0.92; echo "b up to 0.92, B:"; no $G final.py B $D 0.0445 $NODES 0.92
  echo "factor d_p missing in the squared tail bound of the first program, seen by the comparison with the second:"; no $P compare.py 0.9 $D nodp
  if [ $F = 0 ]; then echo "RESULT planted: all 9 wrong inputs rejected"; else echo "RESULT planted: FAILED"; fi; }
collect() { mkdir -p data/s2; cp $D/sums_*.json $D/second_*.json $D/corr_*.json $D/z442_*.json data/; cp $D/s2/*.json data/s2/; cat $D/islice_*.log $D/iboxes_*.log $D/torus_*.log > first.log; cat $D/second_*.log $D/rings_*.log $D/ringz_*.log > second.log; cat $D/compare_*.log > compare.log; for f in tables tailtest planted; do cp $D/$f.log $f.log; done; { tail -1 $D/old1.log; cat $D/old2.log $D/finalA.log $D/finalB.log $D/finalB1.log; } > final.log; grep -h RESULT final.log planted.log tables.log tailtest.log; }
case ${1:-all} in build) build;; node) shift; for b in "$@"; do node $b; done;; extra) extra;; cert) cert;; planted) planted > $D/planted.log; cat $D/planted.log;; collect) collect;;
  all) build; for b in 0.91 0.905 0.9 0.89 0.88 0.865 0.85 0.92; do node $b; done; extra; cert; planted > $D/planted.log; collect;; esac
