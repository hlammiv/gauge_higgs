#!/usr/bin/env bash
# Completing the SU(2)->2T (orbit-locked) phase diagram at small kappa. Plan: docs/phase_diagram_plan.md.  phase_jobs.sh spin | ramp | poly
sd=9000
case $1 in
spin) for L in 8 12 16; do for k in 0.496 0.499 0.502 0.504 0.506 0.508 0.510 0.513 0.517; do for s in cold hot; do sd=$((sd+1))
    echo "pd_spin_L${L}_k${k}_${s}|1|build/orbit_spin $L $k $s 2000 10000 $sd"; done; done; done;;
ramp) up=$(seq -s, 0.5 0.05 2.8); dn=$(seq -s, 2.8 -0.05 0.5); sd=9100
  for L in 8 12; do for b in 3 3.5 4 5 6 8 12; do for s in cold hot; do sd=$((sd+1)); [ $s = cold ] && r=$dn || r=$up
    echo "pd_ramp_L${L}_b${b}_${s}|1|build/orbit_scan 2T $L kappa $b $r $s 200 800 $sd"; done; done; done;;
poly) sd=9200; for L in 8 12 16; do while read k bc; do for x in 0.80 0.90 0.97 1.03 1.10 1.30; do sd=$((sd+1)); s=hot; case $x in 1.*) s=cold;; esac
    echo "pd_poly_L${L}_k${k}_x${x}|1|build/orbit_scan 2T $L beta $k $(python3 -c "print(f'{$x*$bc:.5f}')") $s 500 2500 $sd"; done; done <<< "4 2.4806
8 2.2844
20 2.2013"; done;;
esac
