#!/bin/sh
# One heavy process at a time on a shared machine: takes a lock, refuses to start when swap use is above 70 per cent (macOS) or free memory is low (Linux).
# usage: guard.sh lockdir command...    exit code 75: not started
L="$1/guard.lock"; shift
if ! mkdir "$L" 2>/dev/null; then P=$(cat "$L/pid" 2>/dev/null); if [ -n "$P" ] && kill -0 "$P" 2>/dev/null; then echo "guard: process $P is running, not started" >&2; exit 75; fi; fi
echo $$ > "$L/pid"; trap 'rm -rf "$L"' EXIT
if [ "$(uname)" = Darwin ]; then S=$(sysctl -n vm.swapusage | awk '{t=$3;u=$6;sub("M","",t);sub("M","",u);print (t>0)?int(100*u/t):0}'); else S=$(awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print (a<0.2*t)?100:0}' /proc/meminfo); fi
if [ "$S" -gt 70 ]; then echo "guard: swap at $S per cent, not started" >&2; exit 75; fi
LAYER_GB=${LAYER_GB:-4}; export LAYER_GB; nice -n 15 "$@"
