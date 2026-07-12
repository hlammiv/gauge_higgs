#!/usr/bin/env bash
# E1 confirm on the local desktop: kappa=10 and 12 (lenore does 16). Config-chained anneal + GH_MEAS_2T
# (projected-2T Polyakov). 4 procs x OMP=4. Same fine beta 0.6-1.4, both branches. Shared e1_confirm dir.
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/e1_confirm; mkdir -p "$D"
DESC="1.4,1.3,1.2,1.1,1.0,0.9,0.8,0.7,0.6"; ASC="0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4"
run(){ local k=$1 tag=$2 betas=$3 cold=$4 sd=$5; local ce=""; [ "$cold" = 1 ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_MEAS_2T=1 $ce GH_ANNEAL="$betas" GH_ANNEAL_THERM=400 GH_ANNEAL_MEAS=1200 OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 6 "${betas%%,*}" "$k" 0.113 "$FC" 1200 100 20 0.5 "$sd" > "$D/e1_k${k}_${tag}.out" 2>&1; }
sd=97000
for k in 12 10; do
  sd=$((sd+1)); run "$k" ordered  "$DESC" 1 "$sd" &
  sd=$((sd+1)); run "$k" disorder "$ASC"  0 "$sd" &
done
wait; echo "# DONE e1_confirm_local $(date)"
