#!/bin/zsh
# All runs of REMAINDER.md, two at a time.  usage: run.sh <empty directory outside this folder>    (about 40 minutes on a busy machine; PY = python with numpy, scipy)
H=${0:A:h}; D=${1:?directory}; PY=${PY:-python3}; mkdir -p $D; cd $D
cc -O3 -march=native -ffast-math -o block $H/block.c -lm && ${=PY} -I $H/terms.py terms.tab && ${=PY} -I $H/terms.py big.tab big
q(){ xargs -P 2 -I{} zsh -c './block {}'; }
printf 'plaq^1:- 2.0\nplaq^1:a 1.5\nrect^1:L 0.1\nchair^1:- -0.05\ntwist^2:a 0.1\nplaq^3:a 0.2\nperp21:h 0.05\ncop22:a 0.05\nchl^1:b 0.03\n' > pl.txt
{ for k in 0 8; do for b in 2.3 3 4 6 10; do echo "F terms.tab 8 8 8 8 $b $k 200 40 5 40 10 20 $((RANDOM)) > F_${b}_$k.out"; done; done
  for k in 4 16; do for b in 2.3 4 10; do echo "F terms.tab 8 8 8 8 $b $k 150 20 5 40 10 20 $((RANDOM)) > F_${b}_$k.out"; done; done
  echo "H big.tab 4 4 4 4 pl.txt 100 2000 10 0.05 20 7 > H_pl.out"
  for x in "2.3 0 71" "10 0 72" "2.3 8 73"; do set -- ${=x}; echo "F big.tab 8 8 8 8 $1 $2 150 20 5 60 50 20 $3 > G_$1_$2.out"; done
  for x in "20 0" "40 0" "2.3 32" "4 32"; do set -- ${=x}; echo "F big.tab 8 8 8 8 $1 $2 150 20 5 50 20 20 3$2 > G_$1_$2.out"; done
  echo "L terms.tab 8 4 4 4 2.3 1.695 2.991 36 800 31 > L_2.3.out"; echo "L terms.tab 8 4 4 4 10 7.117 19.280 36 800 32 > L_10.out"
  for x in "2.3 0" "4 0" "10 0" "2.3 8" "4 8" "10 8"; do set -- ${=x}; echo "C terms.tab 8 8 8 8 $1 $2 100 600 3 4 0 20 4$2 > C_$1_$2.out"; done
  for k in 0 8; do for b in 2.2 2.3 2.4; do echo "F terms.tab 8 4 4 4 $b $k 200 4000 3 0 0 20 6$k > X_${b}_$k.out"; done; done } | q
cat > all.txt <<'X'
u 0 0 0
u 0 0 63
u 0 0 7
u 0 0 56
u 0 0 1
u 0 0 8
u 0 0 3
u 0 0 24
u 0 0 15
u 0 0 36
c 0.3 0.3 0
c 0.6 0.6 0
c 0.9 0.9 0
c 1.2 1.2 0
c 1.5708 1.5708 0
c 0.6 0 0
c 1.2 0 0
c 0 1.2 0
c 0.9 0.9 63
c 0.5 0.5 63
c 1.2 1.2 63
c 0.9 0.9 7
c 0.9 0.9 56
c 0.6 1.4 0
c 1.4 0.6 0
c 0.6 0.6 7
c 0.6 0.6 56
r 0 0 0
r 0 0 0
t 1 0 0
t 2.3 0 0
t 2.3 0 0
t 3 0 0
t 4 0 0
t 6 0 0
t 10 0 0
t 2.3 0 63
t 4 0 63
t 4 0 7
t 4 0 56
X
for i in 0 1 2 3; do awk "NR%4==($i+1)%4" all.txt > f$i.txt; done
cat > g0.txt <<'X'
t 1.5 0 0
t 2.1 0 0
t 2.6 0 0
t 3.5 0 0
t 5 0 0
c .2 .2 0
c .5 .5 0
c .5 .2 0
c .7 .3 0
c .7 0 0
c .9 .5 0
c .8 .8 0
X
cat > g1.txt <<'X'
t 1.8 0 0
t 2.3 0 0
t 3 0 0
t 4.5 0 0
t 7 0 0
c .35 .35 0
c .7 .7 0
c .2 .5 0
c .3 .7 0
c .4 1.0 0
c .5 .9 0
c .9 0 0
X
{ for k in 0 8; do for i in 0 1 2 3; do echo "S big.tab 4 4 4 4 $k 400 f$i.txt 9$i > S${k}_$i.out"; done; done; for i in 0 1; do echo "S big.tab 4 4 4 4 0 700 g$i.txt 8$i > Sm0_$i.out"; done } | q
${=PY} -I $H/coef.py $D F_2.3_0.out h23; ${=PY} -I $H/coef.py $D F_2.3_8.out n23
{ for n in 2 4 8; do for t in h23 n23; do echo "H terms.tab 4 4 4 4 k_${t}_$n.txt 150 1500 9 0.07 20 5$n > H_${t}_$n.out"; done; done; for t in h23 n23; do echo "H terms.tab 4 4 4 4 k_${t}_16.txt 120 1100 9 0.07 20 516 > H_${t}_16.out"; done } | q
for n in 2 4 8; do echo "h23 $n 0"; echo "n23 $n 8"; done | xargs -P 2 -L 1 ${=PY} -I $H/matched.py $D
${=PY} -I $H/analyse.py $D
