#!/usr/bin/env bash
# 2I phase diagram at small kappa (orbit-locked spin-6 Higgs). Plan: docs/phase_diagram_plan.md.  phase2I_jobs.sh spin | ramp | poly
sd=9500
case $1 in
spin) for L in 6 8 12; do for k in 0.560 0.565 0.570 0.575 0.580 0.585 0.590 0.595 0.600; do for s in cold hot slab; do sd=$((sd+1))
    echo "pi_spin_L${L}_k${k}_${s}|1|GRP=2I build/orbit_spin_g $L $k $s $([ $s = slab ] && echo 100 || echo 1000) 6000 $sd"; done; done; done;;
ramp) up=$(seq -s, 0.5 0.05 3.4); dn=$(seq -s, 3.4 -0.05 0.5); sd=9600
  for L in 6 8; do for b in 7 8 10 12 16 20 24; do for s in cold hot; do sd=$((sd+1)); [ $s = cold ] && r=$dn || r=$up
    echo "pi_ramp_L${L}_b${b}_${s}|1|build/orbit_scan 2I $L kappa $b $r $s 200 800 $sd"; done; done; done;;
poly) sd=9700; for L in 8 12 16; do for k in 8 20; do for b in 2.0 2.2 6.4 7.0; do sd=$((sd+1)); s=hot; case $b in 6.4|7.0) s=cold;; esac
    echo "pi_poly_L${L}_k${k}_b${b}|1|build/orbit_scan 2I $L beta $k $b $s 500 2000 $sd"; done; done; done;;
esac
