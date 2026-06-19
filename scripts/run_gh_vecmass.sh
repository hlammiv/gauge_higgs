#!/bin/bash
# gh_vecmass: gauge-boson (massive vector) mass m_V across the 3 gauge phases -- the "is the weak-coupling /
# frozen-2T phase MASSIVE?" test (#25 + the campaign-plan P1 corroborator of the genuine-Coulomb NULL: 2T
# is discrete-nonabelian -> no continuous residual -> no massless photon, so m_V should be FINITE everywhere).
# Asymmetric Ls^3 x Lt box (Lt = long time dir). The op is the per-config moment-map n^a=Re[phi^dag T^a phi]
# contracted with F (gauge-invariant config-by-config; NO VEV assumed). Most informative at LARGE kappa.
# CAVEAT: gh_vecmass HARDCODES a hot start (gh_vecmass.cpp:126) -- no GH_COLD -- so large-kappa frozen points
# carry the documented hot-start non-equilibration risk; we use long therm + must check the plateau quality
# and the overlap (small/noisy correlator => weak overlap, report as inconclusive not "massless").
cd ~/Desktop/QC/higgs+gauge
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
mkdir -p su2_bt_B/vecmass
CAP=${CAP:-4}; LS=${LS:-6}; LT=${LT:-12}
run() {  # label beta kappa ntherm
  while [ "$(pgrep -c gh_vecmass)" -ge "$CAP" ]; do sleep 4; done
  env GH_FROZEN=1 OMP_NUM_THREADS=2 ./build/gh_vecmass 6 "$LS" "$LT" "$2" "$3" 0.113 "$FC" "$4" 600 4 24 1 1 \
      > "su2_bt_B/vecmass/vm_b${2}_k${3}_$1.out" 2>&1 &
  sleep 0.3
}
run weak   2.6 1 150     # weak-coupling: massive or massless?
run weak   2.6 2 150
run frozen 2.6 8 250     # frozen-2T (large-kappa corroborator; long therm for the hot-start risk)
run frozen 2.8 6 250
run conf   2.0 1 150     # confined control
wait
echo VECMASS_DONE
