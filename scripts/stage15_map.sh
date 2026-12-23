#!/usr/bin/env bash
# hot/cold map for the other SU(3) groups, 6^4, finite kappa only: stage15_map.sh <threads> <out> "<kappas>" "<betas>" "<groups>" <therm> <meas>
export OM_FREE=1 OMP_NUM_THREADS=1; mkdir -p stage15
for g in $5; do for k in $3; do for b in $4; do for s in hot cold; do echo $g $k $b $s; done; done; done; done |
 xargs -P $1 -L1 sh -c 'echo $3 $(OM_START=$3 nice -n 19 build/orbit_mixed_su3 $0 6 6 $1 0 $2 '$6' '$7' 5 | tail -1)' > stage15/$2
