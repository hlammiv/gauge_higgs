#!/usr/bin/env bash
# Stage 6: SU(2) -> 2I, orbit-locked, blind (rules: docs/stage6_rules.md).  stage6_jobs.sh map | scan "<kappas>" "<e0 list>" [seedbase]
if [ "$1" = map ]; then up=$(seq -s, 1 0.5 9); dn=$(seq -s, 9 -0.5 1); sd=8000
  for L in 6 8; do for k in 2 3 4 6 8 12 20 40; do for s in cold hot; do sd=$((sd+1)); [ $s = cold ] && b=$dn || b=$up
    echo "s6map_L${L}_k${k}_${s}|1|build/orbit_gauge 2I $L $k $b $s 300 1000 $sd"; done; done; done
else sd=${4:-8100}
  for L in 8 12; do [ $L = 8 ] && n="4000 20000" || n="3000 10000"
    for k in $2; do case $k in 2) a=8.5;; 3) a=7.0;; 4) a=6.5;; 6|8|12) a=6.0;; *) a=5.75;; esac; for e in $3; do sd=$((sd+1)); echo "s6_L${L}_k${k}_e${e}|1|build/orbit_mixed_v 2I $L $((2*L)) $k $e $a $n $sd"; done; done; done; fi
