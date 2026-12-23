#!/bin/zsh
# run "$@" only if at least 35 per cent memory is free (brief), else refuse
f=$(memory_pressure | tail -1 | grep -o '[0-9]*')
if [ "$f" -lt 35 ]; then echo "GATE: only $f per cent free, not started: $*"; exit 3; fi
echo "GATE: $f per cent free, start"; exec "$@"
