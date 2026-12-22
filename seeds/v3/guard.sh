#!/bin/sh
# One run at a time on a shared machine.  usage: [RUN_GB=2] guard.sh workdir command...     exit code 75: not started, 76: stopped by the watchdog
# WAIT_MIN = minutes to wait for free memory before giving up (default 0).  RUN_GB is the cap for the whole run (all its processes together, measured every 2 seconds); layer itself stops at LAYER_GB = 0.7 RUN_GB.
# Start (macOS): cap <= 2 GB: at least 35 per cent of memory free and swap used < 6 GB; cap <= 4 GB: 45 per cent and 4 GB.  Linux: free memory twice the cap.
# While running: once a minute the free memory is read; below 20 per cent the run is stopped (its own process ids only).
D="$1"; L="$D/guard.lock"; shift; RUN_GB=${RUN_GB:-2}; LAYER_GB=$(echo "$RUN_GB*0.7" | bc -l); export LAYER_GB
T=0; until mkdir "$L" 2>/dev/null; do P=$(cat "$L/pid" 2>/dev/null); if [ -n "$P" ] && ! kill -0 "$P" 2>/dev/null; then rm -rf "$L"; continue; fi
  T=$((T+3)); if [ $T -gt $((60*${WAIT_MIN:-0})) ]; then echo "guard: run $P is active, not started" >&2; exit 75; fi; sleep 3; done
echo $$ > "$L/pid"; trap 'rm -rf "$L"' EXIT
free() { if [ "$(uname)" = Darwin ]; then memory_pressure | awk '/free percentage/{sub("%","",$5);print int($5)}'; else awk '/MemTotal/{t=$2}/MemAvailable/{a=$2}END{print int(100*a/t)}' /proc/meminfo; fi; }
may() { if [ "$(uname)" = Darwin ]; then S=$(sysctl -n vm.swapusage | awk '{u=$6;sub("M","",u);print int(u)}'); F=$(free); if [ "$(echo "$RUN_GB>2" | bc -l)" = 1 ]; then nf=45; ns=4096; else nf=35; ns=6144; fi; [ "$F" -ge $nf ] && [ "$S" -lt $ns ]
  else F=$(free); S=0; [ "$(awk -v g="$RUN_GB" '/MemAvailable/{print ($2/1e6>2*g)}' /proc/meminfo)" = 1 ]; fi; }
[ "$(echo "$RUN_GB>4" | bc -l)" = 1 ] && { echo "guard: cap above 4 GB refused" >&2; exit 75; }
T=0; until may; do T=$((T+10)); if [ $T -gt $((60*${WAIT_MIN:-0})) ]; then echo "guard: free $F per cent, swap used $S MB, not started" >&2; exit 75; fi; sleep 10; done
nice -n 15 "$@" & C=$!; n=0; peak=0
tree() { ps -axo pid=,ppid=,rss= | awk -v r="$C" '{p[$1]=$2;m[$1]=$3}END{for(i in p){j=i;k=0;while(j!=r&&(j in p)&&j>1&&k++<20)j=p[j];if(j==r)print i,m[i]}}'; }
stop() { for q in $(tree | awk '{print $1}'); do kill "$q" 2>/dev/null; done; echo "guard: $1, run stopped" >&2; wait "$C"; exit 76; }
while kill -0 "$C" 2>/dev/null; do sleep 2; n=$((n+1)); R=$(tree | awk '{s+=$2}END{print int(s/1000)}'); [ "${R:-0}" -gt "$peak" ] && peak=$R; [ "${R:-0}" -gt "$(echo "$RUN_GB*1000/1" | bc)" ] && stop "$R MB used, cap $RUN_GB GB"; if [ $((n%30)) = 0 ] && [ "$(free)" -lt 20 ]; then stop "free memory below 20 per cent"; fi; done
wait "$C"; X=$?; echo "guard: exit $X, peak of the run $peak MB, about $((2*n)) s" >&2; exit $X
