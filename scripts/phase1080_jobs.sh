#!/usr/bin/env bash
# Sigma(1080) phase diagram at small kappa: phase1080_jobs.sh ramp|poly|spin   (name|threads|command). No pure-group jobs.
s=11000; up=$(seq -s, 1.2 0.1 5.0); dn=$(seq -s, 5.0 -0.1 1.2)
case $1 in
ramp) for L in 6 4; do for b in 6 7 8 10 12 16 24; do for st in cold hot; do s=$((s+1)); [ $st = cold ] && k=$dn || k=$up; echo "px_ramp_L${L}_b${b}_$st|1|build/orbit_scan_su3 S1080 $L kappa $b $k $st 150 450 $s"; done; done; done;;
poly) s=11500; for L in 8 6 4; do for kb in "8 4.0" "8 5.2" "20 3.6" "20 4.8"; do set -- $kb; s=$((s+1)); echo "px_poly_L${L}_k$1_b$2|1|build/orbit_scan_su3 S1080 $L beta $1 $2 $(awk "BEGIN{print ($2>4.5)?\"cold\":\"hot\"}") 300 1000 $s"; done; done;;
spin) s=11700; for L in 6 8; do for k in 1.61 1.62 1.63 1.64 1.66 1.67 1.68 1.69; do for i in 1 2; do s=$((s+1)); echo "px_spin_L${L}_k${k}_slab$i|1|build/orbit_spin_su3 S1080 $L $k slab 1500 200 $s"; done; done; done;;
*) echo "usage: $0 ramp|poly|spin" >&2; exit 1;; esac
