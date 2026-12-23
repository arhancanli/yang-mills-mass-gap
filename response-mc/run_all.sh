#!/bin/zsh
# run_all.sh DIR : every run of this folder, in the order used (two processes at a time, nice 15; about 95 minutes). DIR must hold the compiled programs box2, box3 (box.c) and ref (ref.c)
D=$1; H=$(cd $(dirname $0); pwd)
# exact 2D check
nice -n 15 $D/box2 2 4 2 2 4 4 0 0 0 0 1 40 40 3 1 > $D/p2d_1 & nice -n 15 $D/box2 4 4 2 2 4 4 0 0 0 0 1 40 40 4 1 > $D/p2d_2 & wait
# main runs
$H/pair.sh $D 2 40 1 1 "1.6 1.6 0 0"
for b in 1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.75 1.8; do $H/pair.sh $D 2 48 1 11 "$b $b 0 0"; done   # NOTE: one seed for all couplings, see TOLERANCE.md, section 5
for b in 2.0 2.1 2.05 2.15 1.9; do $H/pair.sh $D 3 120 1 21 "$b $b 0 0"; done
# q1
(nice -n 15 $D/ref 2 4 4 4 1.28 24000 16000 5 > $D/ref_2 & nice -n 15 $D/ref 3 6 6 6 1.92 2400 6000 6 > $D/ref_3 & wait)
for p in "1.3 1.3 0.15 0.15" "1.3 1.3 0.3 0.3" "1.6 1.6 0.2 0.2" "1.6 1.6 -0.2 -0.2" "1.7 1.6 0 0" "1.8 1.6 0 0"; do $H/pair.sh $D 2 42 0 31 "$p"; done
$H/twist.sh $D 2 32 1.3 1.5 1.6 1.7 1.8
# q2
for p in "2.24 1" "2.2 1" "2.15 0" "2.27 1" "2.1 0"; do x=(${=p}); $H/pair.sh $D 4 250 $x[2] 41 "$x[1] $x[1] 0 0"; done
# q3
for b in 1.95 1.85 2.0 1.9; do $H/pair.sh $D 3 190 0 22 "$b $b 0 0"; done
$H/twist.sh $D 3 75 2.0 2.05 2.1 2.15
# q4
(nice -n 15 $D/ref 4 4 4 4 2.13 4800 8000 7 > $D/ref_4b & nice -n 15 $D/box2 8 8 8 8 2.2986 2.2986 0 0 0 0 0 60 40 77 0 > $D/plaq8 & wait); mv $D/ref_4b $D/ref_4
# q5
for s in 700 701; do (nice -n 15 $D/box3 2 4 4 4 1.30 1.30 0 0 0 0 0 9 40 $s 0 400 > $D/sc_a$s & nice -n 15 $D/box3 2 4 4 4 1.40 1.40 0 0 0 0 0 9 40 700 0 400 > $D/sc_b$s & wait); done
for p in "1.6 51 100" "1.85 52 150" "1.95 53 150" "1.9 54 150"; do x=(${=p}); $H/pair.sh $D 3 $x[3] 0 $x[2] "$x[1] $x[1] 0 0"; done; echo T3
for p in "2.27 61" "2.22 62"; do x=(${=p}); $H/pair.sh $D 4 215 0 $x[2] "$x[1] $x[1] 0 0"; done; echo T4
# q6
for p in "1.3 71" "1.4 72" "1.7 73" "1.2 74"; do x=(${=p}); $H/pair.sh $D 2 55 0 $x[2] "$x[1] $x[1] 0 0"; done
