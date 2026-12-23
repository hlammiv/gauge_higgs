#!/usr/bin/env bash
# coarse hot/cold map for 2O, L=6: stage12_map.sh <threads>; locked Higgs model only (finite kappa)
export OM_FREE=1 OMP_NUM_THREADS=1
for k in 3 5 8 12 20 40 80; do for b in 1.0 1.5 2.0 2.5 3.0 3.5 4.0 4.5 5.0 5.5 6.0 7.0 8.0 9.0; do for s in hot cold; do echo $k $b $s; done; done; done |
 xargs -P $1 -L1 sh -c 'echo $2 $(OM_START=$2 nice -n 19 build/orbit_mixed_w 2O 6 6 $0 0 $1 300 500 5 | tail -1)' > stage12/map/map.txt
