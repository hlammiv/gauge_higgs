#!/usr/bin/env bash
# polite.sh <cap>: campaign jobs give way to everybody else on this machine, whatever nice value the others use. Touches ONLY processes with our program names.
#  1. counts busy threads that are not ours (average of 5 samples, 2 s apart) and lets our jobs use min(cap, CPUs - others - 1); the rest are paused (SIGSTOP, newest first) and resumed later
#  2. lowers our whole sessions (autogroup nice 19) and sets the idle scheduling class: plain nice only ranks processes inside one session on this kernel
# Stops when the file polite.stop exists (then resumes everything).
CAP=$1; N=$(nproc --all); A=orbit_mixed_su3,orbit_pot,orbit_pot6,orbit_pot_su3,orbit_spin_su3,orbit_scan_su3,orbit_mixed_w,orbit_mixed_v,su3_loops,su2_loops_g,orbit_spin_g,h_muca_su3,orbit_scan,heff,heff2; P="^(${A//,/|})\$"; last=""
pids() { ps -o pid=,stat=,user=,comm= --sort=$1 -C $A | awk -v w=$2 -v u=$USER '$3==u && $2!~/^Z/ && ((w=="T") == ($2~/^T/)){if (($4=="heff2") == (w=="T")) print $1; else q = q $1 "\n"} END{printf "%s", q}'; }   # heff2 (short tests) before the long runs: paused last, resumed first
while [ ! -e polite.stop ]; do
  s=0; for i in 1 2 3 4 5; do s=$((s+$(ps -eLo stat=,comm= | awk -v p="$P" '$1~/^R/ && $2!~p && $2!="ps"' | wc -l))); sleep 2; done
  o=$(((s+3)/5)); t=$((N-o-1)); [ $t -gt $CAP ] && t=$CAP; [ $t -lt 0 ] && t=0
  for p in $(pids start_time R; pids start_time T); do echo 19 2>/dev/null > /proc/$p/autogroup; chrt -i -p 0 $p; done 2>/dev/null
  r=($(pids -start_time R)); n=${#r[@]}
  if [ $n -gt $t ]; then kill -STOP ${r[@]:0:$((n-t))}; elif [ $n -lt $t ]; then q=($(pids start_time T)); [ ${#q[@]} -gt 0 ] && kill -CONT ${q[@]:0:$((t-n))}; fi
  m="others $o, ours may use $t"; [ "$m" != "$last" ] && echo "$(date '+%F %T') $m (running before: $n)"; last=$m
done
q=$(pids start_time T); [ -n "$q" ] && kill -CONT $q
