#!/usr/bin/env bash
# Sigma(1080) potential runs (docs/stage8_plan.md): stage8_jobs.sh shift|shape
s=12000; case $1 in
shift) for kb in "12 4.388" "20 4.230" "40 4.130"; do set -- $kb; for r in 30 50 100 200 400 1000; do for st in cold hot; do s=$((s+1)); echo "p8_shift_k$1_r${r}_$st|1|build/orbit_pot_su3 6 6 $1 $r $2 $st 400 3000 $s"; done; done; done;;
shape) s=12100; for kb in "20 4.230" "40 4.130"; do set -- $kb; for r in 100 300; do for w in s72 x6 quad random; do s=$((s+1)); echo "p8_shape_k$1_r${r}_$w|1|OP_PHI=$w build/orbit_pot_su3 4 4 $1 $r $2 cold 1500 1000 $s"; done; done; done;;
*) echo "usage: $0 shift|shape" >&2; exit 1;; esac
