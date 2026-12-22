#!/usr/bin/env bash
# Stage 0 job list: is the large-kappa "ordered" branch on the U(1) orbit?  (a) old potential, (b) f2 = 10 kappa.
UP=0.4,0.6,0.8,1.0,1.2,1.4,1.6,1.8,2.0,2.2,2.4; DN=$(echo $UP | tr , '\n' | tac | paste -sd,)
OLD=0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130; sd=100
for L in 4 6; do for k in 5 8 12; do for v in old f2; do for st in cold hot; do sd=$((sd+1))
  [ $v = old ] && { F=$OLD; n=24; } || { F=0,0,$((10*k)),0,0,0,0; n=40; }
  [ $st = cold ] && { B=$DN; E=GH_COLD=1; } || { B=$UP; E=GH_HOT=1; }
  echo "s0_L${L}_k${k}_${v}_${st}|2|$E GH_FROZEN=1 GH_GUPD=4,1,2 GH_SHAPE=10 GH_ANNEAL=$B GH_ANNEAL_THERM=200 GH_ANNEAL_MEAS=300 build/gh_string 6 $L 1 $k 0.113 $F 300 300 $n 0.5 $sd"
done; done; done; done
