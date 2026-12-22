#!/bin/zsh
# official check: the merged file must pass; the planted file must fail (needs WB4.olean from build.sh)
D=${0:A:h}; OUT=${OUT:-${TMPDIR:-/tmp}/qv-wb}
cd LEAN_PROJECT
LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env lean $D/YMWeakBox.lean > $D/YMWeakBox.log 2>&1
echo "RESULT YMWeakBox exit=$?" >> $D/YMWeakBox.log
LEAN_NUM_THREADS=2 nice -n 15 ~/.elan/bin/lake env zsh -c "LEAN_PATH=\$LEAN_PATH:$OUT lean $D/Planted_MUST_FAIL.lean" > $D/Planted_MUST_FAIL.log 2>&1
echo "RESULT Planted exit=$? (1 expected)" >> $D/Planted_MUST_FAIL.log
