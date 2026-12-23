#!/bin/zsh
# pair.sh DIR T sec snap seed "bE bM cE cM" [twist] : the two boxes T x (2T)^3 and (2T)^4 side by side (two processes, nice 15), output DIR/T_b.._seed_{1,2}
D=$1;T=$2;s=$3;n=$4;sd=$5;p=(${=6});tw=${7:-0};L=$((2*T));mkdir -p $D/out
[[ $(memory_pressure | tail -1 | tr -dc 0-9) -lt 35 ]] && sleep 30   # memory gate: one second look, then skip
[[ $(memory_pressure | tail -1 | tr -dc 0-9) -lt 35 ]] && { echo "memory low, skipped T=$T $6"; exit 0; }
f=$D/out/T${T}_${p[1]}_${p[2]}_${p[3]}_${p[4]}_t${tw}_s$sd
nice -n 15 $D/box2 $T $L $L $L $p $tw 0 0 $s 40 $((2*sd)) $n > ${f}_1 & nice -n 15 $D/box2 $L $L $L $L $p $tw 0 0 $s 40 $((2*sd+1)) $n > ${f}_2 & wait
