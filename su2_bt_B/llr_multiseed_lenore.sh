#!/bin/bash
# SU(2)->2T LLR MULTI-SEED beta_f(kappa) -- average over independent seeds to beat the ~+-0.2 single-run
# statistical scatter into a clean monotonic line (the two-phase RM fixed within-run convergence; this
# fixes the run-to-run noise). L=8, kappa=4/5/6/8, 4 seeds each (kappa=8 gets more cells for deep-kappa
# confinement). Speedups on (value-cache + two-phase RM + adaptive K). CAP=4 x OMP=6 = 24 threads (no
# over-contention -- the 6-job/L=8 over-subscription was the earlier disaster). Per-cell flush -> live.
cd ~/higgs_gauge
mkdir -p su2_bt_B
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
nmd_for(){ case "$1" in 4) echo 24;; 5) echo 24;; 6) echo 26;; 8) echo 28;; *) echo 24;; esac; }
CAP=4
for k in 4 5 6 8; do
  # e-window must straddle BOTH branches: the disordered branch rises with kappa (~0.53 at k=4..6 but
  # ~0.58 at k=8), so widen e_hi for k=8 or its disordered cells fall outside the window and the Maxwell
  # construction BRANCH-PINS to the ordered branch (the lean run came out pinned at k=8 with e_hi=0.48).
  NMD=$(nmd_for "$k"); NC=12; EHI=0.48; [ "$k" = 8 ] && { NC=20; EHI=0.64; }
  for s in 1 2 3 4; do
    out="su2_bt_B/llrms_L8_k${k}_s${s}.out"
    [ -s "$out" ] && grep -q total_trajectories "$out" && continue
    while [ "$(pgrep -c su2_llr)" -ge "$CAP" ]; do sleep 5; done
    seed=$((500 + 10*k + s))
    env GH_LLR_HEATBATH=1 GH_FROZEN=1 OMP_NUM_THREADS=6 ./build/su2_llr 6 8 "$k" 0.113 "$FC" \
        0.06 "$EHI" "$NC" 0.7 40 20 0.5 "$NMD" 30 12 "$seed" > "$out" 2>&1 &
    sleep 0.5
  done
done
wait
echo "multi-seed beta_f done: kappa 4/5/6/8 x 4 seeds"
