#!/usr/bin/env bash
# Stage 3 (blind). map: 28 jobs, uniform beta 1..4. scan "<k1 k2 ..>": mixed-phase beta_c, uniform e0 grid, two volumes.
# Ranges are generic; no literature beta_f enters. No pure-H runs.
if [ "$1" = map ]; then up=$(seq -s, 1 0.2 4); dn=$(seq -s, 4 -0.2 1); sd=3000
  for L in 8 12; do for k in 1 2 3 4 6 8 12; do for s in cold hot; do sd=$((sd+1)); [ $s = cold ] && b=$dn || b=$up
    echo "s3map_L${L}_k${k}_${s}|1|build/orbit_gauge 2T $L $k $b $s 500 2000 $sd"; done; done; done
else sd=${3:-4000}
  for L in 8 12; do [ $L = 8 ] && n="4000 20000" || n="3000 10000"
    for k in $2; do for e in 0.15 0.20 0.25 0.30 0.35 0.40 0.45; do sd=$((sd+1))
      echo "s3_L${L}_k${k}_e${e}|1|build/orbit_mixed 2T $L $((2*L)) $k $e 1.8 $n $sd"; done; done; done; fi
