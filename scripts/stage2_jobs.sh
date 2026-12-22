#!/usr/bin/env bash
# Stage 2: mixed-phase beta_c(kappa) for U(1)->Z_q. Same uniform e0 grid for every q, kappa (no target-based windows).
# stage2_jobs.sh <L>   (lattice L^3 x 2L)
L=$1; sd=$((L*1000))
for q in 2 3 4; do for k in 1.5 2 3 5 8; do for e in 0.20 0.25 0.30 0.35 0.40 0.45 0.50; do sd=$((sd+1))
  echo "s2_L${L}_q${q}_k${k}_e${e}|1|build/u1_mixed $q $L $((2*L)) $k $e 0.7 4000 20000 $sd"
done; done; done
