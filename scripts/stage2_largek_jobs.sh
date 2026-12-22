#!/usr/bin/env bash
# Stage 2 extension: kappa = 12, 20 at 12^3x24, same uniform e0 grid for every q.
# Chosen AFTER seeing the L=8 q=3 fit miss by 2.1 sigma; report fits with and without these points.
sd=12500
for q in 2 3 4; do for k in 12 20; do for e in 0.20 0.25 0.30 0.35 0.40 0.45 0.50; do sd=$((sd+1))
  echo "s2_L12_q${q}_k${k}_e${e}|1|build/u1_mixed_s2 $q 12 24 $k $e 0.7 4000 20000 $sd"
done; done; done
