#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/plaqhist_deepk; mkdir -p "$D"
run(){ local k=$1 b=$2 sd=$3
  GH_FROZEN=1 GH_GUPD=4,1,2 GH_COLD=1 GH_DUMP_PLAQHIST="$D/ph_k${k}_b${b}.dat" OMP_NUM_THREADS=1 nice -n 5 \
    build/gh_string 6 4 "$b" "$k" 0.113 "$FC" 2000 8000 20 0.5 "$sd" > "$D/run_k${k}_b${b}.out" 2>&1; }
sd=9000
# deep kappa ladder (does the +1/2 spike emerge / w_gap shrink as coset fluctuation dies?)
for kb in "16 0.9" "16 1.1" "20 0.85" "20 1.05" "30 0.8" "30 1.0" "50 0.75" "50 0.95"; do
  sd=$((sd+1)); run $kb $sd &
  while [ "$(jobs -rp|wc -l)" -ge 10 ]; do wait -n; done
done
wait; echo "# DONE plaqhist_deepk $(date)"
