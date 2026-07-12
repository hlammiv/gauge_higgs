#!/usr/bin/env bash
# E1 confirm: is beta_f~1.0 the 2T center-deconfinement? Config-chained anneal at kappa=16 with GH_MEAS_2T
# (projected-2T Polyakov). If yes, P_2T_abs jumps across beta_f. Fine beta 0.6-1.4, both branches.
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/e1_confirm; mkdir -p "$D"; K=16
DESC="1.4,1.3,1.2,1.1,1.0,0.9,0.8,0.7,0.6"; ASC="0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4"
run(){ local tag=$1 betas=$2 cold=$3 sd=$4; local ce=""; [ "$cold" = 1 ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_MEAS_2T=1 $ce GH_ANNEAL="$betas" GH_ANNEAL_THERM=400 GH_ANNEAL_MEAS=1200 OMP_NUM_THREADS=8 nice -n 5 \
    build/gh_string 6 6 "${betas%%,*}" "$K" 0.113 "$FC" 1200 100 20 0.5 "$sd" > "$D/e1_k${K}_${tag}.out" 2>&1; }
run ordered  "$DESC" 1 98001 &
run disorder "$ASC"  0 98002 &
wait; echo "# DONE e1_confirm $(date)"
