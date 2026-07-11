#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/linkhist; mkdir -p "$D"
run(){ local L=$1 k=$2 b=$3 sd=$4 nm=$5
  GH_FROZEN=1 GH_GUPD=4,1,2 GH_COLD=1 GH_DUMP_LINKHIST="$D/link_L${L}_k${k}_b${b}.dat" OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 "$L" "$b" "$k" 0.113 "$FC" 1500 "$nm" 20 0.5 "$sd" > "$D/run_L${L}_k${k}_b${b}.out" 2>&1; }
sd=7000
# 2T-confined window (beta above freeze, below 2T-deconf): scan beta at k=8,12; L4 (fast, many) + L6 (confirm)
for kb in "8 1.3" "8 1.6" "8 1.9" "12 1.2" "12 1.5" "12 1.8" "6 1.7" "6 2.0"; do
  set -- $kb; sd=$((sd+1)); run 4 "$1" "$2" $sd 6000 &
  while [ "$(jobs -rp|wc -l)" -ge 5 ]; do wait -n; done
done
for kb in "8 1.5" "12 1.5"; do
  set -- $kb; sd=$((sd+1)); run 6 "$1" "$2" $sd 3000 &
done
wait; echo "# DONE linkhist $(date)"
