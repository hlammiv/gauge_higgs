#!/usr/bin/env bash
# guard.sh <cap> <queue pid>: keep the number of RUNNING campaign processes <= cap by pausing (SIGSTOP) our loop jobs, which have the lowest priority; resume them when there is room.
CAP=$1; Q=$2; A=orbit_mixed_su3,orbit_pot_su3,orbit_spin_su3,orbit_scan_su3,su3_loops,su2_loops_g; W=su3_loops,su2_loops_g
while kill -0 $Q 2>/dev/null || [ -n "$(ps -o pid= -C $W)" ]; do
  n=$(ps -o stat= -C $A | grep -vc '^[TZ]')
  if [ $n -gt $CAP ]; then ps -o pid=,stat= --sort=-start_time -C $W | awk '$2!~/^[TZ]/{print $1}' | head -$((n-CAP)) | xargs -r kill -STOP
  elif [ $n -lt $CAP ]; then ps -o pid=,stat= --sort=start_time -C $W | awk '$2~/^T/{print $1}' | head -$((CAP-n)) | xargs -r kill -CONT; fi
  sleep 3; done
