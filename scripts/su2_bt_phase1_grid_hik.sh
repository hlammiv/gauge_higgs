#!/usr/bin/env bash
# REBALANCE: after the k<=6 grid (phase1_grid) finishes on lenore, take over the k=8 column that was
# local's -> free lenore's 32 cores do it ~3x faster. Self-triggering: waits for the DONE marker, then
# runs k=8 into a SEPARATE dir (phase1_grid_hik) so it never collides with phase1_grid or the rsync.
set -u; cd "$(dirname "$0")/.."
# 1) wait for the low-k grid to finish (its runner echoes "# DONE phase1_grid ..." to run.log)
until grep -q "DONE phase1_grid" su2_bt_B/phase1_grid/run.log 2>/dev/null; do sleep 60; done
sleep 5
# 2) run k=8 (26 runs) at full width now that k<=6 is done
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/phase1_grid_hik; mkdir -p "$D"
NMEAS=2500; MAXJOBS=14; NTHERM=1000; K=8
run(){ local b=$1 st=$2 sd=$3
  local ce=""; [ "$st" = cold ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_PROGRESS=1 $ce GH_DUMP_LLINK="$D/ser_k${K}_b${b}_${st}.dat" OMP_NUM_THREADS=2 nice -n 5 \
    build/gh_string 6 6 "$b" "$K" 0.113 "$FC" "$NTHERM" "$NMEAS" 20 0.5 "$sd" > "$D/g_k${K}_b${b}_${st}.out" 2>&1; }
sd=70000
for b in 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6 2.8; do
  for st in cold hot; do
    sd=$((sd+1))
    grep -q "chi_plaq =" "$D/g_k${K}_b${b}_${st}.out" 2>/dev/null && continue
    run "$b" "$st" "$sd" &
    while [ "$(jobs -rp|wc -l)" -ge "$MAXJOBS" ]; do wait -n; done
  done
done
wait; echo "# DONE phase1_grid_hik k=8 $(date)"
