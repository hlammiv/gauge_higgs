#!/usr/bin/env bash
# ANNEAL re-run: config-chained beta ramp to cure cold-start wrong-well trapping in the large-kappa
# transition window. For each contaminated kappa (10,12,16) run TWO adiabatic branches:
#   ordered  = cold start at high beta, ramp DOWN  (should stay high-plaq, no dips)
#   disorder = hot  start at low  beta, ramp UP    (stays low-plaq)
# The gap between the two branches = the genuine 1st-order hysteresis loop; where it closes ~ beta_f.
# 6 procs x OMP=2 = 12 threads (fits the freed desktop). Output: per-beta tables in su2_bt_B/anneal/.
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/anneal; mkdir -p "$D"
DESC="1.8,1.6,1.4,1.2,1.0,0.8,0.6,0.4"   # ordered branch: high->low
ASC="0.4,0.6,0.8,1.0,1.2,1.4,1.6,1.8"    # disordered branch: low->high
run(){ local k=$1 tag=$2 betas=$3 cold=$4 sd=$5
  local ce=""; [ "$cold" = 1 ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 $ce GH_ANNEAL="$betas" GH_ANNEAL_THERM=300 GH_ANNEAL_MEAS=800 OMP_NUM_THREADS=2 nice -n 5 \
    build/gh_string 6 6 "${betas%%,*}" "$k" 0.113 "$FC" 1000 100 20 0.5 "$sd" > "$D/anneal_k${k}_${tag}.out" 2>&1; }
sd=90000
for k in 16 12 10; do
  sd=$((sd+1)); run "$k" ordered  "$DESC" 1 "$sd" &
  sd=$((sd+1)); run "$k" disorder "$ASC"  0 "$sd" &
done
wait; echo "# DONE anneal $(date)"
