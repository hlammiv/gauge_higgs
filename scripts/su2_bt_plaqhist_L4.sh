#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/plaqhist_L4; mkdir -p "$D"
run(){ local k=$1 b=$2 sd=$3
  GH_FROZEN=1 GH_GUPD=4,1,2 GH_COLD=1 GH_DUMP_PLAQHIST="$D/ph_k${k}_b${b}.dat" OMP_NUM_THREADS=1 nice -n 5 \
    build/gh_string 6 4 "$b" "$k" 0.113 "$FC" 1500 6000 20 0.5 "$sd" > "$D/run_k${k}_b${b}.out" 2>&1; }
sd=8000
for kb in "12 1.05" "12 1.15" "12 1.3" "12 1.6" "8 1.3" "8 1.5" "6 1.6" "6 1.9" "4 2.3" "4 2.5"; do
  sd=$((sd+1)); run $kb $sd &
  while [ "$(jobs -rp|wc -l)" -ge 10 ]; do wait -n; done
done
wait; echo "# DONE plaqhist_L4 $(date)"
