#!/bin/bash
# LEANER local heatbath multi-seed for k5/6/8 (k4 kept from the full-budget run). L=8, 2 seeds each,
# ncells=10 (k8:14), NRM=12, K=25, nseed=15 -> cell-1 ~3 min (vs ~9). ETA ~1 h. Then commit code+line.
cd ~/Desktop/QC/higgs+gauge
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
nmd_for(){ case "$1" in 5) echo 24;; 6) echo 26;; 8) echo 28;; *) echo 24;; esac; }
CAP=4
for k in 5 6 8; do
  NMD=$(nmd_for "$k"); NC=10; [ "$k" = 8 ] && NC=14
  for s in 1 2; do
    out="su2_bt_B/llrms_L8_k${k}_s${s}.out"
    while [ "$(pgrep -c su2_llr)" -ge "$CAP" ]; do sleep 5; done
    seed=$((500 + 10*k + s))
    env GH_LLR_HEATBATH=1 GH_FROZEN=1 OMP_NUM_THREADS=4 ./build/su2_llr 6 8 "$k" 0.113 "$FC" \
        0.06 0.48 "$NC" 0.7 25 12 0.5 "$NMD" 15 12 "$seed" > "$out" 2>&1 &
    sleep 0.5
  done
done
wait
echo MSLEAN_DONE
