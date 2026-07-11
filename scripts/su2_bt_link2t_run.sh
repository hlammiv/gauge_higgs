#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/link2t; mkdir -p "$D"
run(){ local L=$1 k=$2 b=$3 sd=$4 nm=$5
  GH_FROZEN=1 GH_GUPD=4,1,2 GH_COLD=1 GH_DUMP_LINK2T="$D/l2t_L${L}_k${k}_b${b}.dat" OMP_NUM_THREADS=4 nice -n 5 \
    build/gh_string 6 "$L" "$b" "$k" 0.113 "$FC" 1500 "$nm" 20 0.5 "$sd" > "$D/run_L${L}_k${k}_b${b}.out" 2>&1; }
sd=5500
for kb in "8 0.3" "8 0.5" "8 0.7" "12 0.3" "12 0.5"; do
  set -- $kb; sd=$((sd+1)); run 4 "$1" "$2" $sd 8000 &
  while [ "$(jobs -rp|wc -l)" -ge 5 ]; do wait -n; done
done
run 6 8 0.4 5599 3000 &
wait; echo "# DONE link2t $(date)"
