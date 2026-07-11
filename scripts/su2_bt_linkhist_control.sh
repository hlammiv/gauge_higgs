#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/linkhist
run(){ local k=$1 b=$2 sd=$3 st=$4
  local ce=""; [ "$st" = cold ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 $ce GH_DUMP_LINKHIST="$D/link_L4_k${k}_b${b}_${st}.dat" OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 4 "$b" "$k" 0.113 "$FC" 1500 6000 20 0.5 "$sd" > "$D/ctl_k${k}_b${b}_${st}.out" 2>&1; }
run 8 0.7 7701 cold &   # below freeze, cold: should MELT to disordered -> continuum (control)
run 8 0.5 7702 cold &   # deep below freeze -> continuum
wait; echo "# DONE linkhist_control $(date)"
