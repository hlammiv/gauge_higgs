#!/usr/bin/env bash
# fill_queue.sh <jobs> <outdir> <cap>: start each job (name|threads|command, 1 thread each) only when OUR total of simulation processes on this machine is < cap
# and load <= MAX_LOAD. For filling slots left by other queues of this campaign without exceeding the total.
J=$1; O=$2; CAP=$3; mkdir -p $O; P=orbit_pot,orbit_pot6,su2_muca,su2_muca_g,su2_loops,su2_loops_g,orbit_gauge,orbit_mixed,orbit_mixed_v,orbit_mixed_pure,orbit_spin,orbit_spin_g,orbit_scan,orbit_mixed_su3,h_muca_su3,orbit_spin_su3,orbit_scan_su3,orbit_pot_su3,su3_loops,orbit_mixed_w,heff
export OMP_NUM_THREADS=1
while IFS='|' read -r n t c <&3; do [ -e $O/$n.done ] && continue
  until [ $(ps -o pid= -C $P | wc -l) -lt $CAP ] && awk -v m=${MAX_LOAD:-33} '{exit !($1+1<=m)}' /proc/loadavg; do sleep 10; done
  ( ulimit -v 1000000; nice -n 19 bash -c "$c" >$O/$n.out 2>$O/$n.err 3<&- && touch $O/$n.done || echo "$(date '+%F %T') FAIL $n" >>$O/queue.log ) & echo "$(date '+%F %T') run $n" >>$O/queue.log; sleep 5
done 3<$J; wait; echo "$(date '+%F %T') all done" >>$O/queue.log
