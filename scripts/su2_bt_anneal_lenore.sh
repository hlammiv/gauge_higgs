#!/usr/bin/env bash
# Anneal on lenore's free cores: cure the 3 non-sensible large-k cold points (k10 b0.8, k12 b1.0, k16 b0.8)
# via config-chained beta ramps. Both branches per kappa; OMP=4 on the 32-core box for speed.
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/anneal_lenore; mkdir -p "$D"
DESC="1.8,1.6,1.4,1.2,1.0,0.8,0.6,0.4"; ASC="0.4,0.6,0.8,1.0,1.2,1.4,1.6,1.8"
run(){ local k=$1 tag=$2 betas=$3 cold=$4 sd=$5
  local ce=""; [ "$cold" = 1 ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 $ce GH_ANNEAL="$betas" GH_ANNEAL_THERM=400 GH_ANNEAL_MEAS=1200 OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 6 "${betas%%,*}" "$k" 0.113 "$FC" 1200 100 20 0.5 "$sd" > "$D/anneal_k${k}_${tag}.out" 2>&1; }
sd=95000
for k in 16 12 10; do
  sd=$((sd+1)); run "$k" ordered  "$DESC" 1 "$sd" &
  sd=$((sd+1)); run "$k" disorder "$ASC"  0 "$sd" &
done
wait; echo "# DONE anneal_lenore $(date)"
