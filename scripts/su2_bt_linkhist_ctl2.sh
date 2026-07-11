#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/linkhist
run(){ local k=$1 b=$2 sd=$3
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_COLD=1 GH_DUMP_LINKHIST="$D/link_L4_k${k}_b${b}_ctl.dat" OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 4 "$b" "$k" 0.113 "$FC" 1500 6000 20 0.5 "$sd" > "$D/ctl2_k${k}_b${b}.out" 2>&1; }
# SMALL kappa = weak hopping = links NOT localized -> spikes must VANISH (continuum). The valid control.
run 0.5 1.5 6601 &
run 1.0 1.5 6602 &
run 2.0 1.5 6603 &
run 4.0 1.5 6604 &   # intermediate: does localization TURN ON with kappa?
wait; echo "# DONE linkhist_ctl2 $(date)"
