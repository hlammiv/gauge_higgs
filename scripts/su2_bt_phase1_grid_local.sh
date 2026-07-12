#!/usr/bin/env bash
# LOCAL offload of the expensive high-kappa tail (the band lenore reaches LAST), into a SEPARATE dir
# so it never collides with the rsync'd lenore phase1_grid. 12 single-thread jobs, gentle nice on the
# shared desktop. Same binary/args/env as scripts/su2_bt_phase1_grid.sh (ntherm=1000 for all k>=8).
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/phase1_grid_local; mkdir -p "$D"
NMEAS=2500; MAXJOBS=12; NTHERM=1000
run(){ local k=$1 b=$2 st=$3 sd=$4
  local ce=""; [ "$st" = cold ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_PROGRESS=1 $ce GH_DUMP_LLINK="$D/ser_k${k}_b${b}_${st}.dat" OMP_NUM_THREADS=1 nice -n 10 \
    build/gh_string 6 6 "$b" "$k" 0.113 "$FC" "$NTHERM" "$NMEAS" 20 0.5 "$sd" > "$D/g_k${k}_b${b}_${st}.out" 2>&1; }
sd=50000
for k in 16 12 10 8; do                       # highest kappa first -> fills the TOP of the map first
  for b in 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6 2.8; do
    for st in cold hot; do
      sd=$((sd+1)); run "$k" "$b" "$st" "$sd" &
      while [ "$(jobs -rp|wc -l)" -ge "$MAXJOBS" ]; do wait -n; done
    done
  done
done
wait; echo "# DONE phase1_grid_local $(date)"
