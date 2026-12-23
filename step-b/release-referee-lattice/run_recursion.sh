#!/bin/zsh
# usage: ./run_recursion.sh   (about one minute; writes recursion.log)
B=$(mktemp -d); cc -O2 -o $B/r recursion.c -lm; R=$B/r
{ for v in A B; do for L in 1000 1000000; do $R 0.058 $L 1000 $v; done; done
for L in 16 17 20 28 64 256 10000; do $R 0.058 $L 100000 A; done
echo "--- other rows (claimed rate*L: P=0.030 L>=1: 0.03; P=0.04445 L=2: 0.01; P=0.049 L=3: 0.0075; P=0.052 L=4: 0.01; P=0.055 L=64: 0.03)"
for L in 1 2 3 4 5 6 10; do $R 0.030 $L 100000 A; done
$R 0.04445 2 100000 A; $R 0.049 3 100000 A; $R 0.052 4 100000 A; $R 0.055 64 100000 A; $R 0.058 1 100000 A
echo "--- which P still grows, L=10^4, up to 400 L"; for P in 0.0592 0.0594 0.0596; do $R $P 10000 400 A | tail -1; done; } > recursion.log 2>&1
