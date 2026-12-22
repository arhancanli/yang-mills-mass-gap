#!/bin/zsh
# check.sh FILE : compile one file alone against the compiled Mathlib; output next to the file as FILE.log
f=${1:A}; s=$SECONDS
cd LEAN_PROJECT
LEAN_NUM_THREADS=2 nice -n 15 /usr/bin/time -p ~/.elan/bin/lake env lean $f > ${f:r}.log 2>&1; r=$?
echo "$(basename $f) exit=$r time=$((SECONDS-s))s errors=$(grep -c 'error' ${f:r}.log) sorry=$(grep -c 'sorry' ${f:r}.log)"
sed "s|${f:h}/||" ${f:r}.log | cut -c1-300 | head -${N:-60}
