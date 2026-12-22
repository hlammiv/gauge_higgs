#!/usr/bin/env bash
# Replacement for u1_muca runs whose range (e >= 0.10) cut off the ordered peak (q=3 all kappa; q=4 kappa=5,8). Range now 0.01-0.70.
# L=8 is dropped for q=3,4: the slab barrier (~60-140 e-folds) gives too few crossings. L=4,6 supply the volume check. arg: L4 | L6
sd=900
for q in 3 4; do for k in 3 5 8; do for r in 1 2; do sd=$((sd+1))
  [ $1 = L4 ] && echo "mu_L4_q${q}_k${k}_r${r}|1|build/u1_muca $q 4 $k 400000 800000 $sd 0.01 0.70 276"
  [ $1 = L6 ] && [ "$q$k" != 43 ] && echo "mu_L6_q${q}_k${k}_r${r}|1|build/u1_muca $q 6 $k 600000 1200000 $((sd+50)) 0.01 0.70 276"
done; done; done; true
