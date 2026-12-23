#!/bin/zsh
# twist.sh DIR T sec b1 b2 ... : box T x (2T)^3 with centre twists in the planes (0,1); (0,1),(0,2); (0,1),(0,2),(0,3); two runs at a time
D=$1;T=$2;s=$3;shift 3;L=$((2*T));j=()
for b in $@; do for k in 1 3 7; do j+=("$b $k"); done; done
i=1; while (( i <= $#j )); do for q in 0 1; do x=(${=j[$((i+q))]}); [[ -n "$x" ]] && nice -n 15 $D/box2 $T $L $L $L $x[1] $x[1] 0 0 $x[2] 0 0 $s 40 $((900+i+q)) 0 > $D/out/tw_${T}_$x[1]_$x[2] & done; wait; i=$((i+2)); done
